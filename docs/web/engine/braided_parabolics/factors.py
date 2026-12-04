"""Names distinguish a Borel and a coinvariance leg from categorical duality."""
from enum import Enum


class Factor(str, Enum):
    NEGATIVE_RIGHT = "negative_right"
    POSITIVE_RIGHT = "positive_right"
    NEGATIVE_LEFT = "negative_left"
    POSITIVE_LEFT = "positive_left"
    NEGATIVE_RIGHT_DUAL = "negative_right_dual"
    POSITIVE_RIGHT_DUAL = "positive_right_dual"

    @property
    def dual(self):
        return self.value.endswith("_dual")

    @property
    def positive(self):
        return self.value.startswith("positive")

    @property
    def left_coinvariants(self):
        return self.value.endswith("_left")

    @classmethod
    def parse(cls, name):
        aliases = {"B": cls.NEGATIVE_RIGHT, "C": cls.POSITIVE_RIGHT,
                   "B'": cls.NEGATIVE_RIGHT_DUAL, "C'": cls.POSITIVE_RIGHT_DUAL,
                   "(B')^op": cls.POSITIVE_LEFT, "(C')^op": cls.NEGATIVE_LEFT}
        return aliases[name] if name in aliases else cls(name)
