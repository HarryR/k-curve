"""Compare prepared centered translations with repeated two-slope updates."""
from timeit import repeat
from draft import ChordChart, ChordMotion, Curve
from draft.eisenstein import ONE


def check():
    E = Curve.toy(79, 3)
    C = ChordChart.at(E, (25, 67))
    states = [(0, 71)]
    for _ in range(96):
        prev, curr = states[-1]
        states.append((curr, C.next_slope(prev, curr)))
    assert len(set(states)) == 97
    reverse = ChordMotion(C, -ONE)
    for n in range(97):
        block = ChordMotion.advance(C, n)
        assert reverse * block * reverse == block.inverse()
        for i, pair in enumerate(states):
            assert block.on_slopes(*pair) == states[(i+n) % 97]
    print("97 starting positions x 97 strides passed")

    def timed(fn):
        return min(repeat(fn, number=5, repeat=3))*1e6/(5*len(states))

    for n in (1, 4, 17, 64):
        def replay():
            for prev, curr in states:
                for _ in range(n):
                    prev, curr = curr, C.next_slope(prev, curr)

        block = ChordMotion.advance(C, n)
        def prepared():
            for pair in states:
                block.on_slopes(*pair)

        def fresh():
            for pair in states:
                ChordMotion.advance(C, n).on_slopes(*pair)

        print(f"{n:2} steps, us per pair: replay={timed(replay):.2f} "
              f"prepared={timed(prepared):.2f} fresh={timed(fresh):.2f}")


if __name__ == '__main__':
    check()
