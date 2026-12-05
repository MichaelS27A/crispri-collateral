"""Flag CRISPRi screen hits whose signal may come from a genomic neighbour.

Inputs: a hit list, a reference annotation, a table of measured collateral
effects, and optionally a list of essential genes. Neighbours are matched from
the annotation, not stored.
"""

from __future__ import annotations

import gzip

import numpy as np
import pandas as pd
from scipy import stats

# Thresholds. All PROVISIONAL: none has been calibrated.
CLOSE_BP = 1_000          # within this, red on geometry alone
MAX_BP = 50_000           # neighbours beyond this are ignored
CONSISTENT_EFFECT = -0.50  # pooled effect at or below this can go black
CONSISTENT_MIN_K = 3       # evaluable in at least this many datasets
CONSISTENT_MIN_FRAC = 0.6  # fraction of datasets individually past the effect
CONSISTENT_MAX_I2 = 0.75   # above this the pair is heterogeneous, not consistent
AMBER_EFFECT = -0.50
GREEN_MIN_K = 3            # green needs this much support; less is grey


# --- reference annotation -------------------------------------------------

def read_annotation(path) -> pd.DataFrame:
    """GTF or TSV -> gene_symbol, chrom, strand, tss (strand-aware gene start)."""
    path = str(path)
    if ".gtf" not in path:
        return pd.read_csv(path, sep="\t")

    opener = gzip.open if path.endswith(".gz") else open
    rows = []
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attrs = dict(
                t.strip().split(" ", 1)
                for t in f[8].strip().rstrip(";").split(";")
                if " " in t.strip()
            )
            symbol = attrs.get("gene_name", "").strip('"')
            if symbol:
                rows.append((
                    symbol, f[0], f[6],
                    int(f[3]) if f[6] == "+" else int(f[4]),
                    attrs.get("gene_biotype", attrs.get("gene_type", "")).strip('"'),
                    attrs.get("gene_id", "").strip('"'),
                ))
    return pd.DataFrame(rows, columns=["gene_symbol", "chrom", "strand", "tss", "biotype", "gene_id"])


def neighbour_pairs(genes: pd.DataFrame, window: int = MAX_BP) -> pd.DataFrame:
    """All directed pairs within `window`. Directed: A->B and B->A both appear."""
    out = []
    for chrom, sub in genes.dropna(subset=["chrom", "tss"]).groupby("chrom", sort=False):
        sub = sub.sort_values("tss").reset_index(drop=True)
        pos = sub["tss"].to_numpy(dtype="int64")
        lo = np.searchsorted(pos, pos - window, "left")
        hi = np.searchsorted(pos, pos + window, "right")
        n = hi - lo
        target = np.repeat(np.arange(len(pos)), n)
        offset = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
        neighbour = np.repeat(lo, n) + offset
        keep = target != neighbour
        target, neighbour = target[keep], neighbour[keep]
        out.append(pd.DataFrame({
            "target_gene": sub["gene_symbol"].to_numpy()[target],
            "neighbour_gene": sub["gene_symbol"].to_numpy()[neighbour],
            "distance_bp": np.abs(pos[neighbour] - pos[target]),
            "chrom": chrom,
            "neighbour_biotype": sub.get("biotype", pd.Series(index=sub.index, dtype=object)).to_numpy()[neighbour],
        }))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(
        columns=["target_gene", "neighbour_gene", "distance_bp", "chrom", "neighbour_biotype"]
    )


# --- pooling across datasets ----------------------------------------------

def pool(evidence: pd.DataFrame, key=("target_gene", "neighbour_gene")) -> pd.DataFrame:
    """Random-effects pool per pair: DerSimonian-Laird tau^2, Hartung-Knapp variance."""
    key = list(key)
    df = evidence.dropna(subset=["effect", "effect_se"]).copy()
    df = df[np.isfinite(df.effect) & np.isfinite(df.effect_se) & df.effect_se.gt(0)]
    if df.dataset.isna().any() or df.duplicated(key + ['dataset']).any():
        raise ValueError('Expected one effect per pair per independent dataset')
    if df.empty:
        return pd.DataFrame(columns=key + ["effect", "ci_low", "ci_high", "i2", "k", "n_below"])

    df["v"] = df["effect_se"] ** 2
    df["a"] = 1 / df["v"]
    df["a_th"] = df["a"] * df["effect"]
    df["a2"] = df["a"] ** 2

    s = df.groupby(key).agg(
        sum_a=("a", "sum"), sum_a_th=("a_th", "sum"),
        sum_a2=("a2", "sum"), k=("effect", "size"),
    )
    # Q two-pass: the expanded form loses precision to cancellation when the
    # datasets agree closely, which is exactly the case that decides I^2.
    s["phi"] = s["sum_a_th"] / s["sum_a"]
    df = df.merge(s[["phi"]], left_on=key, right_index=True)
    df["adev2"] = df["a"] * (df["effect"] - df["phi"]) ** 2
    s["q"] = df.groupby(key)["adev2"].sum()
    s["u"] = s["sum_a"] - s["sum_a2"] / s["sum_a"]
    s["tau2"] = np.where(s["u"] > 0, np.maximum(0, (s["q"] - s["k"] + 1) / s["u"]), 0.0)

    df = df.merge(s[["tau2"]], left_on=key, right_index=True)
    df["w"] = 1 / (df["v"] + df["tau2"])
    df["w_th"] = df["w"] * df["effect"]
    g2 = df.groupby(key)
    s[["sum_w", "sum_w_th"]] = g2.agg(sum_w=("w", "sum"), sum_w_th=("w_th", "sum"))
    s["mu"] = s["sum_w_th"] / s["sum_w"]

    df = df.merge(s[["mu"]], left_on=key, right_index=True)
    df["wdev2"] = df["w"] * (df["effect"] - df["mu"]) ** 2
    s["sum_wdev2"] = df.groupby(key)["wdev2"].sum()

    k = s["k"].to_numpy()
    v_hk = np.where(
        k > 1,
        np.maximum(s["sum_wdev2"] / np.maximum((k - 1) * s["sum_w"], 1e-300), 1 / s["sum_w"]),
        1 / s["sum_w"],
    )
    crit = np.where(k > 1, stats.t.ppf(0.975, np.maximum(k - 1, 1)), stats.norm.ppf(0.975))
    half = crit * np.sqrt(v_hk)

    out = pd.DataFrame({
        "effect": s["mu"],
        "ci_low": s["mu"] - half,
        "ci_high": s["mu"] + half,
        "i2": np.where(s["q"] > 0, np.maximum(0, (s["q"] - k + 1) / s["q"]), 0.0),
        "k": k,
    }, index=s.index)
    out["n_below"] = df[df["effect"] <= CONSISTENT_EFFECT].groupby(key).size()
    out["n_below"] = out["n_below"].fillna(0).astype(int)
    return out.reset_index()


# --- flagging --------------------------------------------------------------

ACTION = {
    "black": "do not attribute without orthogonal evidence",
    "red": "check the neighbour before believing the call",
    "amber": "collateral possible, inspect",
    "grey": "insufficient evidence; see reason and coverage",
    "green": "no flag under the stated rule; see reason and coverage",
}
SEVERITY = {"black": 4, "red": 3, "amber": 2, "grey": 1, "green": 0}


def flag_pairs(pairs: pd.DataFrame) -> pd.DataFrame:
    """Assign a flag and an evidence level to each pair. Expects columns:
    distance_bp, effect, ci_high, i2, k, n_below, essential, modelled_effect."""
    p = pairs
    k = p["k"].fillna(0)
    close = p["distance_bp"] <= CLOSE_BP

    consistent = (
        (k >= CONSISTENT_MIN_K)
        & (p["effect"] <= CONSISTENT_EFFECT)
        & (p["n_below"].fillna(0) / k.replace(0, np.nan) >= CONSISTENT_MIN_FRAC)
        & (p["ci_high"] < 0)
        & (p["i2"].fillna(0) <= CONSISTENT_MAX_I2)
    )

    p = p.assign(
        evidence_level=np.select(
            [k > 0, p["modelled_effect"].notna()], ["measured", "modelled"], "none"
        ),
        flag=np.select(
            [
                consistent,
                close & p["essential"].fillna(False),
                close,
                p["effect"] <= AMBER_EFFECT,
                p["modelled_effect"] <= AMBER_EFFECT,
                (k >= GREEN_MIN_K) & (p.get("ci_low", np.nan) > AMBER_EFFECT),
            ],
            ["black", "black", "red", "amber", "amber", "green"],
            # grey, not green: no measurement is not an all-clear
            default="grey",
        ),
    )
    return p.assign(action=p["flag"].map(ACTION))


def annotate(
    hits: pd.DataFrame,
    genes: pd.DataFrame,
    evidence: pd.DataFrame | None = None,
    essential: pd.DataFrame | None = None,
    kernel: dict | None = None,
    cell_line: str | None = None,
    gene_column: str | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Returns (flagged hits, per-pair detail)."""
    gene_column = gene_column or next(
        (c for c in ("gene", "gene_symbol", "target", "target_gene", "symbol") if c in hits.columns),
        None,
    )
    if gene_column is None:
        raise ValueError(f"no gene column in hit list; got {sorted(hits.columns)}")

    pairs = neighbour_pairs(genes)
    pairs = pairs[pairs["target_gene"].isin(hits[gene_column])]

    pooled = pool(evidence) if evidence is not None and len(evidence) else None
    if pooled is not None:
        pairs = pairs.merge(pooled, on=["target_gene", "neighbour_gene"], how="left")
    for col in ("effect", "ci_low", "ci_high", "i2", "k", "n_below"):
        if col not in pairs.columns:
            pairs[col] = np.nan

    pairs["essential"] = pairs["neighbour_gene"].isin(essential_set(essential, cell_line))

    if kernel:
        pairs["modelled_effect"] = np.where(
            pairs["k"].fillna(0) > 0,
            np.nan,
            -abs(kernel["alpha"] * kernel["kappa"] * np.exp(-pairs["distance_bp"] / kernel["lambda_bp"])),
        )
    else:
        pairs["modelled_effect"] = np.nan

    pairs = flag_pairs(pairs).sort_values(["target_gene", "distance_bp"])

    rank = pairs["flag"].map(SEVERITY)
    worst = pairs.loc[rank.groupby(pairs["target_gene"]).idxmax()]
    summary = hits.merge(
        worst[["target_gene", "flag", "action", "neighbour_gene", "distance_bp"]].rename(
            columns={"neighbour_gene": "driver_gene", "distance_bp": "driver_distance_bp"}
        ),
        left_on=gene_column, right_on="target_gene", how="left",
    ).drop(columns=["target_gene"])
    # Preserve the input even when the user's gene column is named target_gene.
    if gene_column not in summary:
        summary[gene_column] = hits[gene_column].to_numpy()
    no_pair = summary.flag.isna()
    summary['reason'] = summary.flag.map({'black':'high_priority', 'red':'close_neighbour',
        'amber':'pooled_or_modelled_repression','green':'pooled_interval_excludes_repression',
        'grey':'insufficient_evidence'})
    summary.loc[no_pair,'reason'] = np.where(summary.loc[no_pair,gene_column].isin(genes.gene_symbol),
                                               'no_neighbour_in_window','gene_not_found')
    summary['flag'] = summary.flag.fillna('grey')
    has_coordinates = genes.chrom.notna() & pd.to_numeric(genes.tss, errors='coerce').notna()
    known_empty = summary.reason.eq('no_neighbour_in_window')
    complete = summary[gene_column].isin(genes.loc[has_coordinates, 'gene_symbol'])
    summary.loc[known_empty & complete, 'flag'] = 'green'
    summary.loc[known_empty & ~complete, 'reason'] = 'incomplete_target_annotation'
    ambiguous = set(genes.loc[genes.gene_symbol.duplicated(keep=False), 'gene_symbol'])
    summary.loc[summary[gene_column].isin(ambiguous), ['flag','reason','driver_gene','driver_distance_bp']] = ['grey','ambiguous_identifier',None,np.nan]
    summary['action'] = summary.flag.map(ACTION)
    return summary, pairs


def essential_set(essential: pd.DataFrame | None, cell_line: str | None) -> set:
    """Common-essential genes, with cell-line rows overriding for the genes they name."""
    if essential is None or essential.empty:
        return set()
    out = set(essential.loc[(essential["scope"] == "common") & essential["essential"], "gene_symbol"])
    if cell_line is not None:
        rows = essential[essential["scope"] == cell_line]
        out |= set(rows.loc[rows["essential"], "gene_symbol"])
        out -= set(rows.loc[~rows["essential"], "gene_symbol"])
    return out
