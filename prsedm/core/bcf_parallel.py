"""Compatible single-score batch API backed by the interval scoring engine."""
from .batch_engine import score_memberships


def process_batch(batch, bcf_files, samples, col, impute, refbcf, log_handle=None,
                  totals_only=False, fetch_mode="auto"):
    result = score_memberships(batch, bcf_files, samples, col, impute, refbcf,
                               keep_contributions=not totals_only, fetch_mode=fetch_mode)
    rows = result.logs[0]
    if log_handle and rows:
        if log_handle.tell() == 0:
            log_handle.write("contig_id\tposition\tref\talt\teffect_allele\tstatus\tvariant_af\tvariant_r2\n")
        for row in rows:
            log_handle.write("\t".join(map(str, row))+"\n")
    contributions = [result.totals[0]] if totals_only else result.contributions
    return (contributions, result.names, rows, int(result.counts[0, 0]),
            int(result.counts[0, 1]), int(result.counts[0, 2]))
