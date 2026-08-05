"""nspc IR v0.1 — document model, validation, lowering to the reference model.

Mirrors sdk/ir/ir-spec.md exactly. This is setup/compile-time code, not a hot
path, so it favors clarity and strict validation over micro-optimization.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from nspc.factor_solver import Factor as _KernelFactor
from nspc.factor_solver import FactorModel as _FactorModel

IR_VERSION = "0.1"
_SUPPORTED_MAJOR = 0


class IRValidationError(ValueError):
    """Raised when an IR document is malformed or unsupported."""


@dataclass(slots=True)
class Factor:
    vars: tuple[int, ...]
    energy: np.ndarray  # shape [q]*rank

    def rank(self) -> int:
        return len(self.vars)


@dataclass(slots=True)
class Schedule:
    rounds: int = 500
    restarts: int = 8
    damping: float = 0.4
    temperature_start: float = 3.0
    temperature_end: float = 0.02
    noise: float = 0.1
    seed: int = 0


@dataclass(slots=True)
class Readout:
    policy: str = "argmax"
    outputs: Any = "all"  # "all" or list[int]


@dataclass(slots=True)
class IRDocument:
    q: int
    n: int
    unary: np.ndarray  # shape [n, q]
    factors: list[Factor] = field(default_factory=list)
    schedule: Schedule = field(default_factory=Schedule)
    readout: Readout = field(default_factory=Readout)
    name: str = "ir-model"
    ir_version: str = IR_VERSION

    # ---- construction -------------------------------------------------
    @classmethod
    def from_dict(cls, doc: dict[str, Any]) -> "IRDocument":
        version = str(doc.get("ir_version", IR_VERSION))
        _check_version(version)
        model = doc["model"]
        q = int(model["q"])
        n = int(model["n"])
        unary = np.asarray(model["unary"], dtype=np.float64)
        factors = [
            Factor(
                vars=tuple(int(v) for v in f["vars"]),
                energy=np.asarray(f["energy"], dtype=np.float64),
            )
            for f in model.get("factors", [])
        ]
        sched_raw = doc.get("schedule", {})
        temp = sched_raw.get("temperature", {})
        schedule = Schedule(
            rounds=int(sched_raw.get("rounds", 500)),
            restarts=int(sched_raw.get("restarts", 8)),
            damping=float(sched_raw.get("damping", 0.4)),
            temperature_start=float(temp.get("start", 3.0)),
            temperature_end=float(temp.get("end", 0.02)),
            noise=float(sched_raw.get("noise", 0.1)),
            seed=int(sched_raw.get("seed", 0)),
        )
        read_raw = doc.get("readout", {})
        readout = Readout(
            policy=str(read_raw.get("policy", "argmax")),
            outputs=read_raw.get("outputs", "all"),
        )
        instance = cls(
            q=q,
            n=n,
            unary=unary,
            factors=factors,
            schedule=schedule,
            readout=readout,
            name=str(model.get("name", "ir-model")),
            ir_version=version,
        )
        instance.validate()
        return instance

    def to_dict(self) -> dict[str, Any]:
        return {
            "ir_version": self.ir_version,
            "model": {
                "name": self.name,
                "q": self.q,
                "n": self.n,
                "unary": self.unary.tolist(),
                "factors": [
                    {"vars": list(f.vars), "energy": f.energy.tolist()}
                    for f in self.factors
                ],
            },
            "schedule": {
                "rounds": self.schedule.rounds,
                "restarts": self.schedule.restarts,
                "damping": self.schedule.damping,
                "temperature": {
                    "start": self.schedule.temperature_start,
                    "end": self.schedule.temperature_end,
                },
                "noise": self.schedule.noise,
                "seed": self.schedule.seed,
            },
            "readout": {"policy": self.readout.policy, "outputs": self.readout.outputs},
        }

    # ---- validation ---------------------------------------------------
    def validate(self) -> "IRDocument":
        _check_version(self.ir_version)
        if self.q < 2:
            raise IRValidationError("q must be >= 2")
        if self.n < 1:
            raise IRValidationError("n must be >= 1")
        if self.unary.shape != (self.n, self.q):
            raise IRValidationError(
                f"unary must have shape ({self.n}, {self.q}), got {self.unary.shape}"
            )
        for f in self.factors:
            if f.rank() < 1:
                raise IRValidationError("factor rank must be >= 1")
            if any(v < 0 or v >= self.n for v in f.vars):
                raise IRValidationError(f"factor references variable outside 0..{self.n-1}")
            if f.energy.shape != tuple([self.q] * f.rank()):
                raise IRValidationError(
                    f"factor energy shape must be {[self.q]*f.rank()}, got {list(f.energy.shape)}"
                )
        s = self.schedule
        if s.rounds < 2:
            raise IRValidationError("schedule.rounds must be >= 2")
        if s.restarts < 1:
            raise IRValidationError("schedule.restarts must be >= 1")
        if not 0.0 < s.damping <= 1.0:
            raise IRValidationError("schedule.damping must be in (0, 1]")
        if s.temperature_start <= 0 or s.temperature_end <= 0:
            raise IRValidationError("temperatures must be > 0")
        if s.noise < 0:
            raise IRValidationError("schedule.noise must be >= 0")
        if self.readout.policy != "argmax":
            raise IRValidationError("v0.1 readout.policy must be 'argmax'")
        if self.readout.outputs != "all":
            outs = list(self.readout.outputs)
            if any(o < 0 or o >= self.n for o in outs):
                raise IRValidationError("readout.outputs contains out-of-range variable")
        return self

    # ---- lowering -----------------------------------------------------
    def to_factor_model(self) -> _FactorModel:
        """Lower to the kernel FactorModel (the reference runtime's input)."""
        kernel_factors = [
            _KernelFactor(variables=f.vars, energy=f.energy) for f in self.factors
        ]
        return _FactorModel(
            variable_count=self.n,
            local_states=self.q,
            unary_energy=self.unary,
            factors=kernel_factors,
            name=self.name,
        )

    def output_indices(self) -> np.ndarray:
        if self.readout.outputs == "all":
            return np.arange(self.n)
        return np.asarray(list(self.readout.outputs), dtype=np.int64)


def _check_version(version: str) -> None:
    try:
        major = int(str(version).split(".", 1)[0])
    except (ValueError, IndexError) as exc:
        raise IRValidationError(f"malformed ir_version {version!r}") from exc
    if major > _SUPPORTED_MAJOR:
        raise IRValidationError(
            f"ir_version {version} MAJOR exceeds supported {_SUPPORTED_MAJOR}"
        )
