"""nspc-core: IR loader/validator, reference solver, conformance harness.

The portable correctness anchor of the NSPC SDK. Optimized backends
(nspc-cpu, nspc-cuda, future device backends) must match the reference
solver here on the conformance fixtures. See sdk/ir/ir-spec.md.
"""
from .ir import IRDocument, IRValidationError, Factor, Schedule, Readout
from .reference import reference_solve, ReferenceResult
from .conformance import fixtures, verify_backend

__all__ = [
    "IRDocument",
    "IRValidationError",
    "Factor",
    "Schedule",
    "Readout",
    "reference_solve",
    "ReferenceResult",
    "fixtures",
    "verify_backend",
]

IR_VERSION = "0.1"
