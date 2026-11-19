"""Explicit transport inputs for the synthetic-only S4-1 response core.

The real 12-point table is deliberately not read here. Every input point must be
complete and explicitly marked synthetic; no empirical fallback is provided.
"""
from __future__ import annotations

from dataclasses import dataclass
import json
import math
from numbers import Real
from pathlib import Path
from typing import Mapping


def _finite(name: str, value: Real) -> float:
    if isinstance(value, bool) or not isinstance(value, Real) or not math.isfinite(value):
        raise ValueError(f"{name} must be finite")
    return float(value)


@dataclass(frozen=True)
class TransportPoint:
    gas: str
    pressure_bar: float
    temperature_K: float
    field_V_per_cm: float
    vd_cm_per_us: float
    CT_mm_per_sqrt_cm: float
    CL_mm_per_sqrt_cm: float
    source_id: str
    synthetic: bool = False

    def validate(self) -> "TransportPoint":
        if self.gas not in {"Ar", "Xe"}:
            raise ValueError("gas must be Ar or Xe")
        if self.synthetic is not True:
            raise ValueError("synthetic=True is required for this synthetic-only core")
        for name in ("pressure_bar", "temperature_K", "vd_cm_per_us"):
            if _finite(name, getattr(self, name)) <= 0:
                raise ValueError(f"{name} must be positive")
        if _finite("field_V_per_cm", self.field_V_per_cm) < 0:
            raise ValueError("field_V_per_cm must be nonnegative")
        for name in ("CT_mm_per_sqrt_cm", "CL_mm_per_sqrt_cm"):
            if _finite(name, getattr(self, name)) < 0:
                raise ValueError(f"{name} must be nonnegative")
        if (not isinstance(self.source_id, str) or not self.source_id.strip()
                or self.source_id != self.source_id.strip()):
            raise ValueError("source_id must be nonempty and trimmed")
        return self

    @classmethod
    def from_mapping(cls, values: Mapping[str, object]) -> "TransportPoint":
        if not isinstance(values, Mapping):
            raise ValueError("transport input must be a mapping")
        required = {
            "gas", "pressure_bar", "temperature_K", "field_V_per_cm",
            "vd_cm_per_us", "CT_mm_per_sqrt_cm", "CL_mm_per_sqrt_cm",
            "source_id", "synthetic",
        }
        keys = set(values)
        missing = sorted(required - keys)
        unknown = sorted(keys - required)
        if missing:
            raise ValueError(f"missing transport fields: {','.join(missing)}")
        if unknown:
            raise ValueError(f"unknown transport fields: {','.join(unknown)}")
        return cls(**values).validate()

    @classmethod
    def from_json(cls, path: str | Path) -> "TransportPoint":
        """Read one complete synthetic point, not the incomplete 12-point table."""
        with Path(path).open(encoding="utf-8") as stream:
            values = json.load(stream)
        return cls.from_mapping(values)

    def sigma_mm(self, drift_cm: float) -> float:
        """Transverse Cartesian sigma; CL and vd create no integrated loss."""
        self.validate()
        drift = _finite("drift_cm", drift_cm)
        if drift < 0:
            raise ValueError("drift_cm must be nonnegative")
        sigma = float(self.CT_mm_per_sqrt_cm) * math.sqrt(drift)
        if not math.isfinite(sigma) or sigma < 0:
            raise ValueError("invalid transverse diffusion width")
        return sigma
