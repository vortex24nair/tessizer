"""Heat balance of a store: charging, waiting and discharging.

A path is the list of states the PCM goes through, one after another. Heat is in kJ
per kg and is counted from the start of the path. Rates are in W and times in hours.
"""

from dataclasses import dataclass
from math import ceil, exp, inf, log

from .materials import SAME, at

LONGEST_STEP = 5   # C


@dataclass
class State:
    heat: float          # kJ/kg given off or taken in since the start of the path
    temperature: float   # C
    changed: float       # share of the phase change that is done, 0 to 1


def end_shares(pcm, low, high):
    """Liquid share of the working PCM at the cold end and at the hot end.

    It arrives at the hot end by melting and at the cold end by freezing.
    """
    hot = pcm.liquid_share(high, melting=True)
    return min(pcm.liquid_share(low, melting=False), hot), hot


def path(pcm, low, high, melting, fraction, idle_is_liquid, fine=False):
    """States between the cold end and the hot end, along the real curves.

    Melting goes up the melting curve and freezing comes down the freezing curve.
    `fraction` is the share of the PCM that takes part. The rest only changes
    temperature, and stays liquid in a cooling store and solid in a heating store.
    """
    cold, hot = end_shares(pcm, low, high)
    curve = pcm.curve(melting)

    # Corners of the path, always from cold to hot.
    corners = [(low, cold)]
    for i, (temperature, share) in enumerate(curve):
        if i and melting and curve[i - 1][1] < cold < share:
            corners.append((_crossing(curve[i - 1], curve[i], cold), cold))
        if i and not melting and curve[i - 1][1] < hot < share:
            corners.append((_crossing(curve[i - 1], curve[i], hot), hot))
        if low - SAME <= temperature <= high + SAME:
            corners.append((min(max(temperature, low), high), min(max(share, cold), hot)))
    corners.append((high, hot))
    corners = [c for c in corners if low <= c[0] <= high]
    if not melting:
        corners.reverse()

    varying_cp = callable(pcm.cp_solid) or callable(pcm.cp_liquid)
    points = [corners[0]]
    for (t1, x1), (t2, x2) in zip(corners, corners[1:]):
        steps = max(16 if fine else 8 if varying_cp else 2, ceil(abs(t2 - t1) / LONGEST_STEP))
        for i in range(1, steps + 1):
            points.append((t1 + (t2 - t1) * i / steps, x1 + (x2 - x1) * i / steps))

    energy = _energy_function(pcm, fraction, idle_is_liquid)
    first = energy(*points[0])
    span = abs(points[-1][1] - points[0][1])
    states = []
    for temperature, share in points:
        changed = abs(share - points[0][1]) / span if span else 0
        heat = abs(energy(temperature, share) - first)
        # Without a specific heat, the temperature changes and the heat doesn't.
        if states:
            heat = max(heat, states[-1].heat)
        states.append(State(heat, temperature, changed))
    return states


def _crossing(before, after, share):
    (t1, x1), (t2, x2) = before, after
    return t1 + (t2 - t1) * (share - x1) / (x2 - x1)


def _energy_function(pcm, fraction, idle_is_liquid):
    """kJ/kg held at a temperature and liquid share.

    Energy depends only on the state and not on how the PCM got there, so what goes
    in while charging always comes out again. That is why the latent heat has to vary
    a little with temperature when the solid and liquid have different specific heats.
    """
    idle = (1 - fraction) if idle_is_liquid else 0

    def energy(temperature, share):
        solid = _sensible(pcm.cp_solid, pcm.melts, temperature)
        liquid = _sensible(pcm.cp_liquid, pcm.melts, temperature)
        return solid + (fraction * share + idle) * (pcm.latent_heat + liquid - solid)

    return energy


def _sensible(cp, start, end):
    """kJ/kg between two temperatures, negative when going down."""
    if not callable(cp):
        return cp * (end - start)
    steps = 40
    step = (end - start) / steps
    points = [at(cp, start + step * i) for i in range(steps + 1)]
    return step / 3 * (points[0] + points[-1] + 4 * sum(points[1:-1:2]) + 2 * sum(points[2:-1:2]))


def _average_rate(a, b):
    """Average of a rate that changes evenly with heat moved, weighted by time."""
    if a <= 0 or b <= 0:
        return 0
    return a if abs(a - b) < 1e-9 * a else (b - a) / log(b / a)


def exchange(states, push, leaks, size, mass, start=0, leak_helps=True):
    """Hours to go along a path, and the kJ that leak on the way.

    `push` is the heat flow in W per unit of heat exchanger at each state, and `leaks`
    the W through the wall. A leak speeds up discharging and slows down charging.
    """
    sign = 1 if leak_helps else -1
    hours = leaked = 0
    for i in range(len(states) - 1):
        h1, h2 = states[i].heat, states[i + 1].heat
        if h2 <= start or h2 == h1:
            continue
        push1, leak1 = push[i], leaks[i]
        if h1 < start:
            part = (start - h1) / (h2 - h1)
            push1 += (push[i + 1] - push1) * part
            leak1 += (leaks[i + 1] - leak1) * part
            h1 = start
        rate = _average_rate(size * push1 + sign * leak1,
                             size * push[i + 1] + sign * leaks[i + 1])
        if rate == 0:
            return inf, inf
        time = mass * (h2 - h1) / rate / 3.6
        hours += time
        leaked += (leak1 + leaks[i + 1]) / 2 * time * 3.6
    return hours, leaked


def exchanger_for(states, push, leaks, mass, hours, start=0, leak_helps=True):
    """Size of heat exchanger that goes along a path in this many hours."""
    def speed(size):
        time = exchange(states, push, leaks, size, mass, start, leak_helps)[0]
        return 0 if time == inf else 1 / time if time else inf

    if states[-1].heat <= start:
        return 0
    no_leak = [0] * len(leaks)
    simple = exchange(states, push, no_leak, 1, mass, start)[0] / hours
    spread = max(leak / p for leak, p in zip(leaks, push))
    if spread == 0:
        return simple
    low, high = (max(simple - spread, 0), simple) if leak_helps else (simple, simple + spread)
    target = 1 / hours
    if speed(low) >= target:
        return low

    # Regula falsi with the Illinois correction. Speed is close to a straight line.
    below, above = speed(low) - target, speed(high) - target
    size, side = high, 0
    for _ in range(100):
        if above == below:
            break
        size = (low * above - high * below) / (above - below)
        error = speed(size) - target
        if abs(error) < 1e-12 * target:
            break
        if error > 0:
            high, above = size, error
            below, side = (below / 2 if side == 1 else below), 1
        else:
            low, below = size, error
            above, side = (above / 2 if side == -1 else above), -1
    return size


def wait(states, leak_at, mass, periods):
    """kJ that leak while the store stands, following its temperature.

    `periods` is a list of (hours, ambient temperature). `leak_at(i, ambient)` gives
    the W at state i. If the store runs empty, it goes on leaking as it does when
    empty, which lets the sizing find a store that is big enough.
    """
    i, heat, extra = 0, 0, 0
    last = len(states) - 1
    for hours, ambient in periods:
        left = hours
        while left > 0:
            if i == last:
                extra += leak_at(last, ambient) * left * 3.6
                break
            h1, h2 = states[i].heat, states[i + 1].heat
            if h2 <= heat:
                i += 1
                continue
            a, b = leak_at(i, ambient), leak_at(i + 1, ambient)
            a += (b - a) * (heat - h1) / (h2 - h1)
            if a <= 0:
                break
            rate = _average_rate(a, b)
            needed = mass * (h2 - heat) / rate / 3.6 if rate else inf
            if needed <= left:
                left -= needed
                i, heat = i + 1, h2
                continue
            change = (b - a) / (h2 - heat)       # W per kJ/kg
            x = 3.6 * change * left / mass
            heat += a / change * (exp(x) - 1) if abs(x) > 1e-9 else 3.6 * a * left / mass
            left = 0
    return mass * heat + extra


def temperature_after(states, heat):
    """C once this much heat (kJ/kg) has gone."""
    for before, after in zip(states, states[1:]):
        if heat <= after.heat and after.heat > before.heat:
            part = (heat - before.heat) / (after.heat - before.heat)
            return before.temperature + (after.temperature - before.temperature) * part
    return states[-1].temperature
