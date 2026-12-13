"""Target-independent, exact feature extraction for research notes 71–80."""
from dataclasses import dataclass
from fractions import Fraction
from collections.abc import Callable
from inspect import signature
from pathlib import Path
import sys
import math

from draft import Eis, Zi
from draft.extension import Fqe


@dataclass(frozen=True)
class View:
    note: str
    origin: str
    inputs: tuple[str, ...]
    read: Callable[..., dict]


VIEWS = {}


def view(note, origin):
    def register(fn):
        VIEWS[fn.__name__] = View(note, origin, tuple(signature(fn).parameters), fn)
        return fn
    return register


def _columns(name, value, out):
    if isinstance(value, (Eis, Zi)):
        value = {'a': value.a, 'b': value.b, 'norm': value.norm()}
    elif isinstance(value, Fqe):
        value = {'p': value.F.p, 'degree': value.F.n, 'mod': value.F.mod, 'coeff': value.c}
    if isinstance(value, dict):
        for key, item in value.items():
            _columns(f'{name}.{key}', item, out)
    elif isinstance(value, (tuple, list)):
        for i, item in enumerate(value):
            _columns(f'{name}.{i}', item, out)
    elif value is None or isinstance(value, (int, Fraction)):
        out[name] = value
    else:
        raise TypeError(f'{name}: unsupported feature type {type(value)}')


@dataclass
class FeatureRow:
    values: dict
    missing_inputs: dict


def extract(evidence, views=None):
    """Only read supplied objects. An explicitly supplied None point denotes O."""
    values, missing = {}, {}
    for name in VIEWS if views is None else views:
        spec = VIEWS[name]
        absent = tuple(k for k in spec.inputs if k not in evidence)
        if absent:
            missing[name] = absent
            continue
        result = spec.read(**{k: evidence[k] for k in spec.inputs})
        _columns(name, result, values)
    return FeatureRow(values, missing)


def columns(rows):
    """Fit a column order on a training corpus and reuse it on subsequent rows."""
    return sorted({k for row in rows for k in row.values})


def matrix(rows, schema, *, log_columns=()):
    """Numeric XGBoost input. Missing entries become NaN. Exact rows remain available."""
    import numpy as np
    logs = set(log_columns)
    max_float = float(np.finfo(np.float32).max)
    result = np.full((len(rows), len(schema)), np.nan, dtype=np.float32)
    for i, row in enumerate(rows):
        for j, key in enumerate(schema):
            x = row.values.get(key)
            if x is None:
                continue
            if key in logs and x:
                magnitude = abs(x)
                if isinstance(magnitude, Fraction) and magnitude > max_float:
                    scaled = math.log2(magnitude.numerator + magnitude.denominator) - math.log2(magnitude.denominator)
                else:
                    scaled = math.log2(1 + magnitude)
                x = scaled if x > 0 else -scaled
            if abs(x) > max_float:
                raise ValueError(f'{key} exceeds float32 range, select a scale or omit it')
            result[i, j] = float(x)
    return result


# Several standalone note scripts import siblings as top-level modules and
# update sys.path. Scope their legacy search paths to catalogue loading.
_original_path = sys.path[:]
try:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / '76_code'))
    from . import representations, branches
finally:
    sys.path[:] = _original_path


def extract_event(roles, views=None):
    """Keep before/after, point/scalar, reference and branch observations disjoint."""
    values, missing = {}, {}
    for role, evidence in roles.items():
        row = extract(evidence, views)
        values.update({f'{role}.{k}':v for k,v in row.values.items()})
        missing.update({f'{role}.{k}':v for k,v in row.missing_inputs.items()})
    return FeatureRow(values, missing)
