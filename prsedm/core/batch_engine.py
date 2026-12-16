"""Bounded interval reading and shared dosage decoding for score batches."""
from collections import Counter
from dataclasses import dataclass
import logging
import os

import numpy as np
import pysam

from .scoring import (reference_dosage, scores_from_dosage, impute_score_ref,
                      resolve_site, match_contig_name, summarize_site_for_log)


@dataclass
class BatchResult:
    totals: np.ndarray
    counts: np.ndarray
    logs: list
    contributions: list
    names: list
    metrics: dict


def _windows(positions, max_span=2_000_000, max_gap=50_000):
    """Bound interval scans; isolated/sparse windows use point fetches."""
    positions = sorted(set(int(pos) for pos in positions))
    window = []
    for pos in positions:
        if window and (pos-window[0] > max_span or pos-window[-1] > max_gap):
            yield window
            window = []
        window.append(pos)
    if window:
        yield window


def fetch_sites(reader, contig, positions, metrics, fetch_mode="auto"):
    """Cache only exact-position candidates, preserving duplicate VCF records.

    Resolve_site already rejects records that merely overlap a target SNP.
    Memory is bounded by one batch's requested sites, not chromosome size.
    """
    if fetch_mode not in {"auto", "single"}:
        raise ValueError("fetch_mode must be auto or single")
    sites = {}
    for window in _windows(positions):
        dense = len(window) > 1 and (window[-1]-window[0])/(len(window)-1) <= 10_000
        if fetch_mode == "auto" and dense:
            wanted = set(window)
            sites.update((pos, []) for pos in window)
            metrics["fetch_calls"] += 1
            for record in reader.fetch(contig, window[0]-1, window[-1]):
                metrics["records_scanned"] += 1
                if record.pos in wanted:
                    sites[record.pos].append(record)
        else:
            for pos in window:
                metrics["fetch_calls"] += 1
                records = list(reader.fetch(contig, pos-1, pos))
                metrics["records_scanned"] += len(records)
                sites[pos] = [record for record in records if record.pos == pos]
    return sites


def _failed_log(variant, status="failed"):
    return [variant["contig_id"], int(variant["position"]), "NA", "NA",
            variant["effect_allele"], status, "NA", "NA"]


def _direct_log(site, variant):
    refs, alts, afs, r2s = summarize_site_for_log(site)
    return [variant["contig_id"], int(variant["position"]),
            ",".join(str(value) for value in refs),
            ",".join(str(value) for value in alts), variant["effect_allele"], "direct",
            ",".join(str(value) if value is not None else "NA" for value in afs),
            ",".join(str(value) if value is not None else "NA" for value in r2s)]


def _site_key(site):
    if isinstance(site, dict):
        return ("synthetic_ref", tuple(id(record) for record in site["records"]))
    return ("record", id(site))


def score_memberships(batch, bcf_files, samples, col, impute, refbcf,
                      n_scores=1, keep_contributions=False, fetch_mode="auto"):
    """Reuse raw dosage only for an identical resolved site, preserving NaNs."""
    result = BatchResult(np.zeros((n_scores, len(samples))), np.zeros((n_scores, 3), dtype=int),
                         [[] for _ in range(n_scores)], [], [],
                         dict(fetch_calls=0, records_scanned=0, dosage_decodes=0,
                              shared_dosage_reuses=0, memberships=len(batch)))
    if keep_contributions and n_scores != 1:
        raise ValueError("Per-variant output requires a single score")
    columns = list(batch.columns)
    for contig, group in batch.groupby("contig_id", sort=False):
        contig = str(contig)
        path = (bcf_files.get(contig) or bcf_files.get("chr"+contig)
                or bcf_files.get(contig.removeprefix("chr")) or bcf_files.get("all"))
        if not path or not os.path.isfile(path):
            for values in group.itertuples(index=False, name=None):
                variant = dict(zip(columns, values))
                index = int(variant.get("_score_index", 0))
                result.logs[index].append(_failed_log(variant))
                result.counts[index, 2] += 1
            continue
        with pysam.VariantFile(path, "r") as reader:
            fetch_contig = match_contig_name(reader, contig)
            sites = fetch_sites(reader, fetch_contig, group["position"], result.metrics, fetch_mode)
            remaining = Counter(int(pos) for pos in group["position"])
            dosage_cache = {}
            for values in group.itertuples(index=False, name=None):
                variant = dict(zip(columns, values))
                index = int(variant.get("_score_index", 0))
                pos = int(variant["position"])
                try:
                    site = resolve_site(sites[pos], variant)
                    if site is not None:
                        cache = dosage_cache.setdefault(pos, {})
                        key = _site_key(site)
                        if key not in cache:
                            cache[key] = reference_dosage(site, samples, col)
                            result.metrics["dosage_decodes"] += 1
                        else:
                            result.metrics["shared_dosage_reuses"] += 1
                        dosage, ref = cache[key]
                        scores = scores_from_dosage(dosage, ref, variant["effect_allele"], variant["beta"])
                        log = _direct_log(site, variant)
                        kind, name = 0, "%s:%s" % (variant["contig_id"], pos)
                    elif impute and refbcf:
                        scores = impute_score_ref(samples, variant, refbcf)
                        log = _failed_log(variant, "imputed")
                        kind, name = 1, "%s:%s_imputed" % (variant["contig_id"], pos)
                    else:
                        result.logs[index].append(_failed_log(variant))
                        result.counts[index, 2] += 1
                        continue
                    result.totals[index] += scores
                    result.counts[index, kind] += 1
                    result.logs[index].append(log)
                    if keep_contributions:
                        result.contributions.append(scores)
                        result.names.append(name)
                except Exception:
                    logging.exception("Exception for variant %s:%s", variant["contig_id"], pos)
                    result.logs[index].append(_failed_log(variant))
                    result.counts[index, 2] += 1
                finally:
                    remaining[pos] -= 1
                    if remaining[pos] == 0:
                        dosage_cache.pop(pos, None)
                        sites.pop(pos, None)
    if int(result.counts.sum()) != len(batch):
        raise RuntimeError("Batch membership counts do not reconcile")
    return result
