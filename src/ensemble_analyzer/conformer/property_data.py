"""Per-conformer results of property steps (e.g. QE-g-xTB excited states), per protocol step.

A record keeps numeric values (``values``), short labels (``labels``, e.g. the
QE reference used) and the folder/output they come from; it is saved in the
checkpoint as plain JSON.
"""

from dataclasses import dataclass, field
from typing import Dict, Optional


@dataclass
class PropertyRecord:
    kind: str                                                    # e.g. "qe"
    values: Dict[str, float] = field(default_factory=dict)
    labels: Dict[str, str] = field(default_factory=dict)
    output: str = ""

    def __post_init__(self):
        self.values = {str(k): float(v) for k, v in self.values.items()}
        self.labels = {str(k): str(v) for k, v in self.labels.items()}

    def as_dict(self) -> dict:
        return {"kind": self.kind, "values": dict(self.values), "labels": dict(self.labels),
                "output": self.output}

    @classmethod
    def from_dict(cls, data: dict) -> "PropertyRecord":
        return cls(kind=data["kind"], values=data.get("values", {}), labels=data.get("labels", {}),
                   output=data.get("output", ""))


@dataclass
class PropertyStore:
    data: Dict[int, PropertyRecord] = field(default_factory=dict)

    def add(self, protocol_number: int, record: PropertyRecord) -> None:
        self.data[int(protocol_number)] = record

    def get(self, protocol_number) -> Optional[PropertyRecord]:
        return self.data.get(int(protocol_number))

    def __contains__(self, protocol_number) -> bool:
        return int(protocol_number) in self.data

    def as_dict(self) -> dict:
        return {str(k): v.as_dict() for k, v in self.data.items()}

    def load(self, input_dict: dict) -> None:
        self.data = {int(k): PropertyRecord.from_dict(v) for k, v in (input_dict or {}).items()}
