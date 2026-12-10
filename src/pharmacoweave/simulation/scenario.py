"""Shared identity and observation grid for forward mechanistic scenarios."""

from pydantic import Field, model_validator

from pharmacoweave.core.entities import FiniteFloat, Identifier, Record


class MechanisticScenario(Record):
    study_id: Identifier
    compound_id: Identifier
    context: str = Field(min_length=1)
    source: str = Field(min_length=1)
    times_h: list[FiniteFloat] = Field(min_length=1)

    @model_validator(mode="after")
    def ordered_grid(self):
        if self.times_h[0] < 0 or any(b <= a for a, b in zip(self.times_h, self.times_h[1:], strict=False)):
            raise ValueError("Output times must be nonnegative and strictly increasing.")
        return self
