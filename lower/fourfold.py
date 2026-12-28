"""Compute the key budget from the source law and two split schedules."""

import cube
import mixed
import packet
import quartets as qt
import residual
from arithmetic import F, S, box, down

if not __debug__:
    raise RuntimeError("Assertions required")


def solve():
    savings = mixed.savings()

    def first_test(q, powers, credits):
        return cube.calculate(q, powers, credits, nest=1, verbose=True)

    even, odd = residual.opened(evaluate=first_test)
    shift = qt.payoff(qt.SHIFT) - qt.payoff(F())
    even += qt.EVENT / qt.EVEN * F(shift.l, S)
    print("Open even after final shift", down(box(even)))
    print("Open odd before pooling", down(box(odd)), flush=True)
    result = packet.solve(even, odd, savings)
    assert result > F(9, 500)
    return result


if __name__ == "__main__":
    solve()
