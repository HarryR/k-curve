"""An explicit coefficient model for a fixed subfield of an extension."""

from __future__ import annotations

from collections.abc import Iterable
from random import Random

from .extension import Fq, Fqe, _digits


class FixedSubfield:
    """The degree-d subfield of an ambient finite field, with checked maps."""

    __slots__ = ("ambient", "field", "_basis", "_rows", "_inverse")

    def __init__(self, ambient: Fq, degree: int, candidates: Iterable[Fqe] = ()):
        from sympy import GF, Matrix, factorint
        from sympy.polys.matrices import DomainMatrix

        if degree < 1 or ambient.n % degree:
            raise ValueError("subfield degree must divide the ambient degree")
        self.ambient = ambient
        p = ambient.p
        size = p**degree
        proper_frobenii = [p ** (degree // int(prime)) for prime in factorint(degree)]

        def generates(value: Fqe) -> bool:
            return value.F is ambient and value ** size == value and all(
                value ** power != value for power in proper_frobenii
            )

        generator = next((value for value in candidates if generates(value)), None)
        if generator is None:
            # The relative norm maps onto the nonzero elements of the subfield.
            rng = Random((ambient.q << 16) + degree)
            exponent = (ambient.q - 1) // (size - 1)
            while generator is None:
                value = ambient(_digits(rng.randrange(1, ambient.q), p, ambient.n)) ** exponent
                if generates(value):
                    generator = value

        self._basis = [generator ** i for i in range(degree)]
        matrix = Matrix([value.c for value in self._basis]).T
        _, self._rows = DomainMatrix.from_Matrix(matrix.T).convert_to(GF(p)).rref()
        inverse = matrix.extract(self._rows, range(degree)).inv_mod(p)
        self._inverse = tuple(tuple(int(v) % p for v in row) for row in inverse.tolist())
        modulus = [(-c) % p for c in self._coefficients(generator ** degree)]
        self.field = Fq(p, degree, modulus)

    def _coefficients(self, value: Fqe) -> list[int]:
        selected = [value.c[i] for i in self._rows]
        p = self.ambient.p
        return [sum(a * b for a, b in zip(row, selected)) % p for row in self._inverse]

    def expand(self, value: Fqe) -> Fqe:
        """Embed a native value into the ambient field."""
        if value.F is not self.field:
            raise ValueError("element belongs to a different subfield model")
        p = self.ambient.p
        columns = zip(*(basis.c for basis in self._basis))
        return self.ambient([sum(a * b for a, b in zip(value.c, column)) % p for column in columns])

    def restrict(self, value: Fqe) -> Fqe:
        """Read an ambient element in the native basis, checking membership."""
        if value.F is not self.ambient:
            raise ValueError("element belongs to a different ambient field")
        result = self.field(self._coefficients(value))
        if self.expand(result) != value:
            raise ValueError("element is outside the fixed subfield")
        return result
