"""nspc-core: IR round-trip, validation, reference solve, conformance."""
import numpy as np
import pytest

from nspc_core import IRDocument, IRValidationError, reference_solve, verify_backend
from nspc_core.conformance import fixtures
from nspc_core.reference import document_energy


def test_ir_roundtrip_preserves_document() -> None:
    doc = fixtures()[0].document
    restored = IRDocument.from_dict(doc.to_dict())
    assert restored.q == doc.q and restored.n == doc.n
    assert np.array_equal(restored.unary, doc.unary)
    assert len(restored.factors) == len(doc.factors)
    for a, b in zip(restored.factors, doc.factors):
        assert a.vars == b.vars
        assert np.array_equal(a.energy, b.energy)


def test_validation_rejects_bad_shapes() -> None:
    good = fixtures()[0].document
    bad = IRDocument(q=good.q, n=good.n, unary=np.zeros((good.n, good.q + 1)))
    with pytest.raises(IRValidationError):
        bad.validate()


def test_validation_rejects_future_major_version() -> None:
    doc = fixtures()[0].document.to_dict()
    doc["ir_version"] = "1.0"
    with pytest.raises(IRValidationError):
        IRDocument.from_dict(doc)


def test_reference_reaches_fixture_optimum() -> None:
    for fx in fixtures():
        result = reference_solve(fx.document)
        assert result.energy <= fx.optimal_energy + 1e-9


def test_reference_is_deterministic() -> None:
    doc = fixtures()[0].document
    a = reference_solve(doc)
    b = reference_solve(doc)
    assert np.array_equal(a.states, b.states)
    assert a.energy == b.energy


def test_reference_backend_conforms_to_itself() -> None:
    def backend(document):
        r = reference_solve(document)
        return r.states, r.energy

    reports = verify_backend(backend)
    assert reports, "no fixtures ran"
    for report in reports:
        assert report.passed, f"{report.name}: {report.detail}"


def test_verify_backend_flags_a_wrong_backend() -> None:
    def wrong_backend(document):
        states = np.zeros(document.n, dtype=np.int64)  # all-zero, usually not optimal
        return states, document_energy(document, states)

    reports = verify_backend(wrong_backend)
    assert any(not r.passed for r in reports)
