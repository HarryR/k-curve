"""Fixed blocks for paired cubic exponents. Run python3 -m notes.221_code.pack."""
from random import Random

BLOCK = 58


def size(n):
    blocks, tail = divmod(n, BLOCK)
    return 23 * blocks + ((9**tail - 1).bit_length() + 7)//8


def pack(digits):
    out = bytearray()
    for start in range(0, len(digits), BLOCK):
        chunk = digits[start:start+BLOCK]
        value = 0
        for digit in reversed(chunk):
            if not 0 <= digit < 9:
                raise ValueError(digit)
            value = 9 * value + digit
        out.extend(value.to_bytes(size(len(chunk)), 'little'))
    return bytes(out)


def read(data, index, n):
    if not 0 <= index < n:
        raise IndexError(index)
    block, offset = divmod(index, BLOCK)
    value = int.from_bytes(data[23*block:23*block+23], 'little')
    return divmod(value // 9**offset % 9, 3)


if __name__ == '__main__':
    rng = Random(221)
    assert 9**58 < 2**184 < 9**59
    for n in [*range(118), 123267, 123388]:
        digits = [rng.randrange(9) for _ in range(n)]
        data = pack(digits)
        assert len(data) == size(n)
        assert all(read(data, i, n) == divmod(d, 3) for i, d in enumerate(digits))
    print(size(123267), size(123388))
