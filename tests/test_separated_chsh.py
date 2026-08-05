"""Invariants for the separated-measurement CHSH audit."""
import numpy as np

from nspc.separated_chsh import (
    LOCAL_BOUND,
    TSIRELSON_BOUND,
    audit_all_models,
    max_chsh_joint_amplitude,
)


def test_strictly_local_models_respect_local_bound() -> None:
    for audit in audit_all_models():
        if audit.causal_class == "strictly_local":
            assert audit.separated_settings is True
            assert audit.max_chsh <= LOCAL_BOUND + 1e-9


def test_joint_amplitude_state_reaches_tsirelson() -> None:
    value = max_chsh_joint_amplitude()
    assert np.isclose(value, TSIRELSON_BOUND, atol=1e-9)
    assert np.isclose(value, 2.0 * np.sqrt(2.0), atol=1e-9)
