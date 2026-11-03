import math
from collections.abc import Collection
from typing import Any

import numpy as np


class ArcticNumberMeta(type):
    def __instancecheck__(self, instance: Any, /) -> bool:
        return bool(isinstance(instance, float|int|np.floating|np.integer) and instance < math.inf)


class ArcticNumber(metaclass=ArcticNumberMeta):
    pass


def validate_domain(value : Any) -> None:
    if isinstance(value, Collection):
        for item in value:
            validate_domain(item)
        return
    if isinstance(value, ArcticNumber):
        return
    raise ValueError('Value out of domain.')
