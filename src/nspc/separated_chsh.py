"""Separated-measurement CHSH audit models.

Two sensors receive independent setting bits ``x`` and ``y`` and return
outcomes in {-1, +1}. A carrier model is *strictly local* when neither
sensor's response may depend on the remote setting. Every strictly local
carrier (shared hidden phase, shared randomness, mode-correlated classical
fields) is a convex mixture of deterministic local response tables, so its
maximal CHSH value is the maximum over those tables. Communication models
let one sensor receive a classical message about the remote setting and are
audited separately because they break the separated-measurement premise.
The joint-mode amplitude model evaluates the same CHSH functional on a
nonseparable two-body amplitude state.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass

import numpy as np

LOCAL_BOUND = 2.0
TSIRELSON_BOUND = float(2.0 * np.sqrt(2.0))
ALGEBRAIC_BOUND = 4.0

SETTINGS = ((0, 0), (0, 1), (1, 0), (1, 1))


def chsh_value(correlations: dict[tuple[int, int], float]) -> float:
    """CHSH functional S = E00 + E01 + E10 - E11 in absolute value."""
    return abs(
        correlations[(0, 0)]
        + correlations[(0, 1)]
        + correlations[(1, 0)]
        - correlations[(1, 1)]
    )


def max_chsh_local_deterministic() -> float:
    """Maximum over all deterministic local response tables.

    These tables are the extreme points of every strictly local carrier
    class, so the maximum equals the local hidden-variable bound.
    """
    best = 0.0
    outcomes = (-1, 1)
    for a0, a1, b0, b1 in itertools.product(outcomes, repeat=4):
        a = (a0, a1)
        b = (b0, b1)
        corr = {(x, y): float(a[x] * b[y]) for x, y in SETTINGS}
        best = max(best, chsh_value(corr))
    return best


def max_chsh_bounded_communication(trits: int) -> float:
    """Maximum when one sensor receives ``trits`` of post-setting classical
    communication about the remote setting.

    Zero trits reduces to the strictly local case. One trit is already
    enough to transmit a binary setting exactly, after which the receiving
    sensor can satisfy every CHSH term and reach the algebraic bound. Extra
    trits cannot exceed it.
    """
    if trits <= 0:
        return max_chsh_local_deterministic()
    best = 0.0
    outcomes = (-1, 1)
    # B's table may depend on its own setting y and on the received x.
    for a0, a1 in itertools.product(outcomes, repeat=2):
        for table in itertools.product(outcomes, repeat=4):
            a = (a0, a1)

            def b(y: int, x: int) -> int:
                return table[2 * y + x]

            corr = {(x, y): float(a[x] * b(y, x)) for x, y in SETTINGS}
            best = max(best, chsh_value(corr))
    return best


def max_chsh_joint_amplitude() -> float:
    """CHSH value of the nonseparable joint-mode amplitude state.

    The singlet amplitude state is measured with the standard optimal
    analyser angles; correlations are computed directly from the amplitude
    algebra, matching experiment 11.
    """
    singlet = np.array([0.0, 1.0, -1.0, 0.0], dtype=complex) / np.sqrt(2.0)

    def analyser(theta: float) -> np.ndarray:
        return np.array(
            [
                [np.cos(theta), np.sin(theta)],
                [np.sin(theta), -np.cos(theta)],
            ],
            dtype=complex,
        )

    a_angles = (0.0, np.pi / 2.0)
    b_angles = (5.0 * np.pi / 4.0, 3.0 * np.pi / 4.0)
    corr: dict[tuple[int, int], float] = {}
    for x, y in SETTINGS:
        operator = np.kron(analyser(a_angles[x]), analyser(b_angles[y]))
        corr[(x, y)] = float(np.real(np.conj(singlet) @ operator @ singlet))
    return chsh_value(corr)


@dataclass(frozen=True)
class CarrierAudit:
    model_class: str
    causal_class: str
    communication_trits: int
    separated_settings: bool
    max_chsh: float
    ingredient: str
    scope: str


def audit_all_models() -> list[CarrierAudit]:
    """Return the full separated CHSH audit table."""
    local_max = max_chsh_local_deterministic()
    return [
        CarrierAudit(
            "strict_local_shared_phase",
            "strictly_local",
            0,
            True,
            local_max,
            "shared hidden phase only",
            "spatially separated local sensors; settings not exchanged",
        ),
        CarrierAudit(
            "shared_randomness_local",
            "strictly_local",
            0,
            True,
            local_max,
            "convex shared randomness over local response tables",
            "ordinary local hidden-variable model",
        ),
        CarrierAudit(
            "bounded_communication_0_trits",
            "strictly_local",
            0,
            True,
            max_chsh_bounded_communication(0),
            "no post-setting communication",
            "same boundary as local hidden variables",
        ),
        CarrierAudit(
            "bounded_communication_1_trit",
            "classical_communication",
            1,
            False,
            max_chsh_bounded_communication(1),
            "one trit carries a setting bit",
            "not a separated Bell model; causal setting channel is open",
        ),
        CarrierAudit(
            "bounded_communication_2_trits",
            "classical_communication",
            2,
            False,
            max_chsh_bounded_communication(2),
            "extra classical setting communication",
            "also not a separated Bell model",
        ),
        CarrierAudit(
            "mode_correlated_classical_fields",
            "strictly_local",
            0,
            True,
            local_max,
            "correlated classical field modes only",
            "hidden-mode mixture without remote-setting access",
        ),
        CarrierAudit(
            "joint_mode_amplitude_state",
            "nonclassical_carrier",
            0,
            True,
            max_chsh_joint_amplitude(),
            "nonseparable amplitude carrier state",
            "qubit algebra under separated local measurements",
        ),
    ]
