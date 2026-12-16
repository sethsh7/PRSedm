"""Read union positions once and score overlapping additive PRSs together."""
from collections import deque
from contextlib import ExitStack
import logging

from joblib import Parallel, delayed
import numpy as np
import pandas as pd
import pysam

from .batch_engine import score_memberships
from .utilities import check_bed_type, determine_bcf_type, normalize_bed_contigs


def joint_batches(beds, bcf_files, build, batch_size):
    if int(batch_size) < 1:
        raise ValueError("batch_size must be positive")
    frames = []
    for index, bed in enumerate(beds.values()):
        frame = check_bed_type(bed).rename(columns={"position_"+build:"position"}).copy()
        frame = normalize_bed_contigs(frame, bcf_files)
        frame = frame[["contig_id", "position", "effect_allele", "beta"]].copy()
        frame["_score_index"] = index
        frames.append(frame)
    memberships = pd.concat(frames, ignore_index=True)
    queues = []
    for _, group in memberships.groupby("contig_id", sort=False):
        group = group.sort_values("position", kind="stable").reset_index(drop=True)
        positions = np.unique(group["position"].to_numpy())
        queue = deque()
        values = group["position"].to_numpy()
        for start in range(0, len(positions), batch_size):
            targets = positions[start:start+batch_size]
            first = np.searchsorted(values, targets[0], side="left")
            last = np.searchsorted(values, targets[-1], side="right")
            queue.append(group.iloc[first:last].copy())
        queues.append(queue)
    while any(queues):
        for queue in queues:
            if queue:
                yield queue.popleft()


def score_bcf_many(bcf, beds, col="GT", build="hg38", estimate=None,
                   ntasks=1, batch_size=5000, log_paths=None, fetch_mode="auto"):
    """Return totals, per-score counts, and aggregate performance counters.

    Numeric IPC is scores x donors per batch. It never contains a SNP x donor
    contribution matrix. Results are consumed incrementally in batch order,
    making totals deterministic across worker counts for a fixed batch plan.
    """
    if not beds:
        return {}, {}, {}
    if ntasks < 1 or batch_size < 1:
        raise ValueError("ntasks and batch_size must be positive")
    labels = list(beds)
    bcf_files = determine_bcf_type(bcf)
    with pysam.VariantFile(next(iter(bcf_files.values())), "r") as reader:
        samples = list(reader.header.samples)
    totals = np.zeros((len(labels), len(samples)))
    counts = np.zeros((len(labels), 3), dtype=int)
    metrics = dict(fetch_calls=0, records_scanned=0, dosage_decodes=0,
                   shared_dosage_reuses=0, memberships=0, batches=0)
    batches = joint_batches(beds, bcf_files, build, batch_size)
    arguments = (bcf_files, samples, col, bool(estimate), estimate)
    logging.info("Scoring %s additive PRSs together with %s workers", len(labels), ntasks)
    with ExitStack() as stack:
        handles = {}
        for index, label in enumerate(labels):
            if log_paths and log_paths.get(label):
                handle = stack.enter_context(open(log_paths[label], "w"))
                handle.write("PRS\tcontig_id\tposition\tref\talt\teffect_allele\tstatus\tvariant_af\tvariant_r2\n")
                handles[index] = handle
        if ntasks > 1:
            executor = stack.enter_context(Parallel(n_jobs=ntasks, backend="loky", return_as="generator",
                                                    pre_dispatch=ntasks, batch_size=1))
            results = executor(delayed(score_memberships)(batch, *arguments, n_scores=len(labels),
                                                          fetch_mode=fetch_mode) for batch in batches)
        else:
            results = (score_memberships(batch, *arguments, n_scores=len(labels), fetch_mode=fetch_mode)
                       for batch in batches)
        try:
            for result in results:
                totals += result.totals
                counts += result.counts
                for key, value in result.metrics.items():
                    metrics[key] += value
                metrics["batches"] += 1
                for index, handle in handles.items():
                    handle.writelines(labels[index]+"\t"+"\t".join(map(str,row))+"\n" for row in result.logs[index])
        finally:
            if hasattr(results, "close"):
                results.close()
    expected = np.array([len(check_bed_type(bed)) for bed in beds.values()])
    if not np.array_equal(counts.sum(axis=1), expected):
        raise RuntimeError("Joint score counts do not reconcile with their input tables")
    index = pd.Index(samples, name="IID")
    outputs = {label:pd.DataFrame({"sum":totals[i]},index=index) for i,label in enumerate(labels)}
    stats = {label:counts[i].tolist() for i,label in enumerate(labels)}
    logging.info("Shared scoring performance counters: %s", metrics)
    return outputs, stats, metrics
