"""Real-checkpoint check of the precision policy.

Runs only when LAYA_CHECKPOINT names a staged local model; LAYA_TEST_DEVICE picks cpu (default), mps or cuda.
"""
import os

import pytest

from virtualtissue_xenium.v6.laya_local import PRECISIONS, LocalLaya

CHECKPOINT = os.environ.get("LAYA_CHECKPOINT")
needs_model = pytest.mark.skipif(not CHECKPOINT, reason="set LAYA_CHECKPOINT to a staged local Laya checkpoint")

QUESTION = {"behavior": dict(
    type="choice",
    instructions="Should this cell take the offered opportunity given its local state? RNA provides baseline evidence. "
                 "The simulator controls timing.",
    criteria={"REST": "Defer this opportunity.", "ACTIVATE": "Become activated by local signals."})}


def states(n=12):
    """Inputs of different lengths, so batches are padded differently from single rows."""
    return [dict(tissue="lung", disease="lung adenocarcinoma", intervention="none", cell_type="T_CD4", lineage="T_CD4",
                 state=dict(activated=bool(i % 2), exhausted=False, signal=0., generation=0),
                 neighborhood=dict(neighbor_counts={name: i + k for k, name in enumerate(("B", "malignant", "T_CD8")[:1 + i % 3])},
                                   incoming_signal=.01 * i),
                 time_hours=.25 * i, baseline_RNA={"S_ACT": dict(z=(i - n / 2) / 3, status="available")})
            for i in range(n)]


def test_precision_must_be_declared():
    assert PRECISIONS == ("fp32", "native")
    with pytest.raises(ValueError, match="precision must be one of"):
        LocalLaya("/nonexistent", precision="half")


@needs_model
def test_full_precision_answers_do_not_depend_on_the_batch():
    model = LocalLaya(CHECKPOINT, device=os.environ.get("LAYA_TEST_DEVICE", "cpu"), batch_size=1)
    assert model.precision == "fp32" and model.agent.amp_enabled is False
    single = model.accept_probabilities(states(), QUESTION, "ACTIVATE")
    model.batch_size = 8
    batched = model.accept_probabilities(states(), QUESTION, "ACTIVATE")
    assert len(set(single)) > 1  # the inputs are told apart
    # Laya reports four decimals. A gap beyond one rounding unit means reduced precision is active.
    assert max(abs(a - b) for a, b in zip(single, batched)) <= 1.0001e-4
