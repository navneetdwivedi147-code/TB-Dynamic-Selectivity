import numpy as np
from full_pipeline_v3_audit import S_dynamic_v3, calibrate_youden, meds_20, RT

def boltzmann_weights(energies, rt=RT):
    e = np.asarray(energies, dtype=float)
    assert e.ndim == 1 and len(e) > 0
    e_shifted = e - np.min(e)
    w = np.exp(-e_shifted / rt)
    return w / np.sum(w)

sample_e = np.array([-11.5, -11.0, -10.2, -9.5])
probs = boltzmann_weights(sample_e)
assert np.isclose(probs.sum(), 1.0, atol=1e-12)
print(f"[Audit 2] Boltzmann normalization: {probs.sum():.6f}")

pos_idx = [i for i, m in enumerate(meds_20) if m[1] == 1]
neg_idx = [i for i, m in enumerate(meds_20) if m[1] == 0]

assert len(pos_idx) == 10 and len(neg_idx) == 10, (
    f"Expected 10 positives and 10 negatives; got {len(pos_idx)} and {len(neg_idx)}"
)

scores = np.array([S_dynamic_v3(*m[2:]) for m in meds_20])
labels = np.array([m[1] for m in meds_20])

correct = 0
thresholds = []

for fold in range(5):
    val_idx = [
        pos_idx[2 * fold], pos_idx[2 * fold + 1],
        neg_idx[2 * fold], neg_idx[2 * fold + 1]
    ]
    train_idx = [i for i in range(len(meds_20)) if i not in val_idx]

    threshold, _ = calibrate_youden(labels[train_idx], scores[train_idx])
    thresholds.append(threshold)

    predictions = (scores[val_idx] <= threshold).astype(int)
    correct += int(np.sum(predictions == labels[val_idx]))

print(f"[Audit 3] Held-out accuracy: {correct}/20 ({correct/20*100:.1f}%)")
print(f"[Audit 3] Mean training threshold: {np.mean(thresholds):.3f} kcal/mol")
print("[Audit 4] Proxy results are not biological validation.")
