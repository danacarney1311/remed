"""Read-only evidence for a single out-of-fold prediction. No model fitting."""
from dataclasses import dataclass
from hashlib import sha256

import numpy as np
import pandas as pd
import streamlit as st

from research import A, K, REPS, csv, fingerprints

BANDS = ("[0, 0.3)", "[0.3, 0.5)", "[0.5, 0.7)", "[0.7, 1]")


def band(x):
    return BANDS[int(np.searchsorted([.3, .5, .7], x, side="right"))]


@dataclass
class Evidence:
    selected: pd.Series
    variants: pd.DataFrame
    training: pd.DataFrame
    peers: pd.DataFrame
    scores: pd.DataFrame
    meta: pd.Series
    duplicates: dict
    bits: int


@st.cache_data(show_spinner=False)
def assay_data(aid):
    def subset(name, directory="representation_experiment"):
        frame = csv(name, directory)
        return frame.loc[frame[A] == aid].copy()

    meta = subset("assay_summary", "expansion_audit").squeeze(axis=0)
    manifest = subset("feature_manifest").set_index(K, verify_integrity=True)
    members = subset("fold_memberships")
    summary = subset("representation_summary").set_index(["design", "representation"],
                                                           verify_integrity=True)
    if (len(manifest) != meta.strict or meta.unit != "ug.mL-1" or meta.endpoint != "MIC"
            or not summary.n.eq(len(manifest)).all()):
        raise ValueError("Assay size or measurement definition differs from the panel.")

    fp = fingerprints()
    mat = np.stack([fp[u] for u in manifest.index])
    if mat.shape[1] != 2048 or any(sha256(row.tobytes()).hexdigest() != digest
                                    for row, digest in zip(mat, manifest.binary_digest)):
        raise ValueError("Archived binary inputs differ from the experiment.")
    manifest["bits"] = mat.sum(axis=1)
    mat = mat.astype(np.int32)
    shared = mat @ mat.T
    totals = mat.sum(axis=1)
    sims = pd.DataFrame(shared / (totals[:, None] + totals - shared),
                        index=manifest.index, columns=manifest.index)

    # Train on the complement of the test fold in this partition only.
    partitions = []
    for (design, repeat), z in members.groupby(["design", "repeat"]):
        if not z[K].is_unique or set(z[K]) != set(manifest.index):
            raise ValueError("Incomplete or duplicated fold membership.")
        for fold, test in z.groupby("fold"):
            train = z[z.fold != fold]
            if (not test.train_n.eq(len(train)).all() or not test.test_n.eq(len(test)).all()
                    or (design == "scaffold" and test.scaffold.isin(train.scaffold).any())):
                raise ValueError("The training partition failed its consistency check.")
            best = sims.loc[test[K], train[K]].max(axis=1)
            partitions.append(test.assign(similarity=test[K].map(best)))
    members = pd.concat(partitions)
    members["band"] = members.similarity.map(band)
    keys = [A, K, "design", "repeat", "fold", "scaffold", "train_n", "test_n",
            "model_seed", "binary_group"]
    p = subset("prediction_results")
    p = p.merge(members[keys + ["similarity", "band"]], on=keys, validate="many_to_one")
    if (len(p) != len(members) * (len(REPS) + 1)
            or p.duplicated([K, "design", "repeat", "representation"]).any()
            or not np.array_equal(p.activity_id, p[K].map(manifest.activity_id))
            or not np.allclose(p.standard_value, p[K].map(manifest.standard_value))
            or not np.allclose(p.abs_error, abs(np.log10(p.pred_MIC / p.standard_value)))):
        raise ValueError("Saved predictions and experimental observations disagree.")
    return manifest, members, sims, p, summary, meta


def assess(data, uid, design, repeat, rep):
    manifest, members, sims, p, summary, meta = data
    partition = members[(members.design == design) & (members.repeat == repeat)]
    held = p[(p.design == design) & (p.repeat == repeat)]
    variants = held[held[K] == uid].set_index("representation", verify_integrity=True)
    selected = variants.loc[rep]
    train = partition[partition.fold != selected.fold].set_index(K)[["scaffold"]].copy()
    train["similarity"] = sims.loc[uid, train.index]
    train["same_scaffold"] = train.scaffold.eq(selected.scaffold)
    train = train.sort_values("similarity", ascending=False)
    peers = held[(held.fold == selected.fold) & (held.representation == rep)
                 & (held[K] != uid) & (held.band == selected.band)].sort_values("abs_error")
    duplicates = {}
    for key in REPS:
        digests = manifest[key + "_digest"]
        duplicates[key] = digests.index[(digests == digests.at[uid]) &
                                        (digests.index != uid)].tolist()
    return Evidence(selected, variants, train, peers, summary, meta, duplicates,
                    int(manifest.at[uid, "bits"]))
