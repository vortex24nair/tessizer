"""Draws the figures in the README. Needs matplotlib: python docs/make_figures.py"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

from tessizer import MATERIALS, Store, find, heat
from tessizer.store import _Tank

IMAGES = Path(__file__).parent / "images"
INK, SOFT, GRID = "#191919", "#666666", "#e7e7e7"
BLUE, ORANGE = "#257de0", "#f47230"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
    "axes.edgecolor": "#c2c2c2", "axes.labelcolor": SOFT, "xtick.color": SOFT,
    "ytick.color": SOFT, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "axes.axisbelow": True,
    "axes.titlesize": 11, "axes.titlelocation": "left", "svg.hashsalt": "tessizer",
})

EXAMPLE = dict(mode="heating", delivery=40, source=65, energy=18000, hours=2,
               charge_hours=5, hold_hours=10)


def save(figure, name):
    figure.savefig(IMAGES / name, bbox_inches="tight", pad_inches=0.2, facecolor="white",
                   metadata={"Date": None})
    plt.close(figure)


def heat_flow():
    """Which way the heat goes. Higher in the picture means hotter."""
    figure, axes = plt.subplots(2, 3, figsize=(10, 6.4))
    plans = [
        ("Heating", dict(Source=3, PCM=2, Delivery=1, Room=0),
         ["PCM melts", "PCM stays liquid", "PCM freezes"]),
        ("Cooling", dict(Room=3, Delivery=2, PCM=1, Source=0),
         ["PCM freezes", "PCM stays solid", "PCM melts"]),
    ]
    columns = dict(Source=0, PCM=1.5, Room=1.5, Delivery=3)
    for row, (mode, level, states) in zip(axes, plans):
        for axis, stage, state in zip(row, ("charging", "waiting", "discharging"), states):
            axis.set(xlim=(-0.6, 3.6), ylim=(-0.45, 3.45))
            axis.axis("off")
            axis.set_title(f"{mode}, {stage}\n{state}")
            used = {"PCM", "Room"} | {"charging": {"Source"}, "discharging": {"Delivery"}}.get(
                stage, set())
            for name, y in level.items():
                on = name in used
                axis.add_patch(FancyBboxPatch(
                    (columns[name] - 0.52, y - 0.24), 1.04, 0.48,
                    boxstyle="round,pad=0,rounding_size=0.08", linewidth=1,
                    facecolor="#fde3d5" if name == "PCM" else "white",
                    edgecolor="#878787" if on else "#d7d7d7"))
                axis.text(columns[name], y, name, ha="center", va="center",
                          color=INK if on else "#9c9c9c")

            def arrow(start, end, main):
                (x1, y1), (x2, y2) = ((columns[n], level[n]) for n in (start, end))
                if x1 == x2:
                    y1, y2 = y1 - 0.3, y2 + 0.3
                else:
                    side = 0.57 if x2 > x1 else -0.57
                    x1, x2 = x1 + side, x2 - side
                axis.annotate("", (x2, y2), (x1, y1), arrowprops=dict(
                    arrowstyle="-|>", color=ORANGE, lw=2.6 if main else 1.3,
                    linestyle="-" if main else (0, (3, 2)), shrinkA=0, shrinkB=0,
                    mutation_scale=16 if main else 11))

            if mode == "Heating":
                arrow("PCM", "Room", False)
                if stage != "waiting":
                    arrow(*(("Source", "PCM") if stage == "charging" else ("PCM", "Delivery")),
                          True)
            else:
                arrow("Room", "PCM", False)
                if stage != "waiting":
                    arrow(*(("PCM", "Source") if stage == "charging" else ("Delivery", "PCM")),
                          True)
    figure.text(0.5, 0.03, "Higher = hotter.  Solid arrow: heat moved by the heat exchanger.  "
                "Dashed arrow: leak through the wall.", ha="center", color=SOFT)
    figure.subplots_adjust(hspace=0.3, wspace=0.12, bottom=0.08)
    save(figure, "heat-flow.svg")


def melting_curves():
    pcm = find("SP58")
    figure, axis = plt.subplots(figsize=(7.5, 3.8))
    for melting, color, style in ((True, ORANGE, "-"), (False, BLUE, (0, (6, 2)))):
        points = pcm.curve(melting)
        axis.plot([t for t, _ in points], [100 * x for _, x in points], color=color, lw=2,
                  linestyle=style)
    axis.annotate("Melting, while charging", (58.3, 72), (59.0, 60), color=INK, va="center")
    axis.annotate("Freezing, while\ndischarging", (54.9, 40), (50.0, 48), color=INK, va="center")
    axis.set(xlabel="Temperature (°C)", ylabel="Liquid share (%)", xlim=(48, 64), ylim=(-3, 103))
    axis.set_title("Rubitherm SP58 melts and freezes over a range, at different temperatures")
    save(figure, "melting-curves.svg")


def one_cycle():
    """Temperature of the store through charging, waiting and discharging."""
    store = Store(**EXAMPLE)
    pcm = find("SP58")
    result = store.size(pcm)
    tank, mass = _Tank(store, pcm), result.mass
    times, temperatures = [], []

    def follow(process, size, start, offset):
        states = tank.states[process]
        leaks = tank._leaks(process, mass)
        for i, state in enumerate(states):
            if state.heat < start:
                continue
            hours, _ = heat.exchange(states[:i + 1], tank.push[process][:i + 1], leaks[:i + 1],
                                     size, mass, start, process == "discharging")
            times.append(offset + hours)
            temperatures.append(state.temperature)

    follow("charging", result.ua_charge, 0, 0)
    leak = tank._leak("waiting", mass)
    for i in range(41):
        hours = store.hold_hours * i / 40
        lost = heat.wait(tank.states["discharging"], leak, mass, [(hours, 20)]) if i else 0
        times.append(store.charge_hours + hours)
        temperatures.append(heat.temperature_after(tank.states["discharging"], lost / mass))
    begin = store.charge_hours + store.hold_hours
    follow("discharging", result.ua_discharge, result.waiting_loss / mass, begin)

    figure, axis = plt.subplots(figsize=(9, 4.2))
    end = begin + store.hours
    charging = [(t, y) for t, y in zip(times, temperatures) if t <= store.charge_hours]
    out = [(t, y) for t, y in zip(times, temperatures) if t >= begin]
    axis.fill_between(*zip(*charging), store.source, color=ORANGE, alpha=0.12, lw=0)
    axis.fill_between(*zip(*out), store.delivery, color=BLUE, alpha=0.14, lw=0)
    axis.plot([0, store.charge_hours], [store.source] * 2, color=ORANGE, lw=2, ls=(0, (6, 3)))
    axis.plot([begin, end], [store.delivery] * 2, color=BLUE, lw=2, ls=(0, (6, 3)))
    axis.plot(times, temperatures, color=INK, lw=2)
    for x in (store.charge_hours, begin):
        axis.axvline(x, color="#c2c2c2", lw=1)
    for x, name in ((2.5, "Charging"), (10, "Waiting"), (16, "Discharging")):
        axis.text(x, 69.4, name, ha="center", weight="bold", fontsize=9)
    axis.text(2.5, 66, "Source, 65 °C", ha="center", color=SOFT)
    axis.text(14.85, 40, "Delivery, 40 °C", ha="right", va="center", color=SOFT)
    axis.text(10, 60.2, "Store cools slowly as it leaks", ha="center", color=SOFT)
    arrow = dict(arrowstyle="-|>", lw=2.2, mutation_scale=14, shrinkA=0, shrinkB=0)
    axis.annotate("", (2.0, 58.2), (2.0, 64.6), arrowprops=dict(color=ORANGE, **arrow))
    axis.annotate("", (16.35, 40.6), (16.35, 53.6), arrowprops=dict(color=BLUE, **arrow))
    axis.text(2.2, 61.2, "heat in", va="center", color=SOFT)
    axis.text(16.25, 47, "heat\nout", va="center", ha="right", color=SOFT, fontsize=9)
    axis.set(xlabel="Hours", ylabel="Temperature (°C)", xlim=(0, end), ylim=(37, 72),
             xticks=[0, 5, 10, 15, 17])
    axis.grid(axis="x", visible=False)
    save(figure, "one-cycle.svg")


def what_sets_what():
    hours = [1, 1.5, 2, 3, 4, 6, 8]
    results = [Store(**{**EXAMPLE, "hours": h}).size("SP58") for h in hours]
    figure, (left, right) = plt.subplots(1, 2, figsize=(9, 3.4))
    for axis, values, color, title, unit in (
            (left, [r.mass for r in results], ORANGE, "PCM needed hardly changes", "kg"),
            (right, [r.ua_discharge for r in results], BLUE, "Heat exchanger shrinks", "UA, W/K")):
        axis.plot(hours, values, color=color, lw=2, marker="o", ms=7, mec="white", mew=1.5)
        axis.set(xlabel="Discharge time (hours)", ylabel=unit, xlim=(0.5, 8.5),
                 ylim=(0, max(values) * 1.18))
        axis.set_title(title)
        for i in (0, -1):
            axis.annotate(f"{values[i]:.0f}", (hours[i], values[i]), (0, 9),
                          textcoords="offset points", ha="center")
    figure.tight_layout(w_pad=3)
    save(figure, "energy-and-time.svg")


def database():
    figure, axis = plt.subplots(figsize=(9, 3.8))
    axis.scatter([p.melts for p in MATERIALS], [p.latent_heat for p in MATERIALS], s=36,
                 color=BLUE, alpha=0.75, edgecolor="white", linewidth=0.8)
    axis.set(ylim=(0, 400), xlabel="Melting point (°C)", ylabel="Latent heat (kJ/kg)")
    axis.set_title(f"{len(MATERIALS)} materials")
    for name, label in (("Water/ice", "Water/ice"), ("Erythritol", "Erythritol"),
                        ("Sodium nitrate", "Sodium nitrate"), ("D-Mannitol", "D-Mannitol")):
        pcm = find(name)
        axis.annotate(label, (pcm.melts, pcm.latent_heat), (8, 6), textcoords="offset points",
                      color=SOFT)
    save(figure, "database.svg")


def growth():
    """Volume of the PCM in the example, solid and liquid, inside the store."""
    result = Store(**EXAMPLE).size("SP58")
    figure, axis = plt.subplots(figsize=(8, 2.3))
    rows = ((1, "Solid", result.solid_volume), (0, "Liquid", result.liquid_volume))
    for y, label, volume in rows:
        axis.barh(y, result.volume, height=0.5, color="white", edgecolor="#878787", lw=1)
        axis.barh(y, volume, height=0.5, color="#fde3d5", edgecolor="#878787", lw=1)
        axis.text(volume / 2, y, f"PCM {volume:.1f} L", ha="center", va="center")
        axis.text((volume + result.volume) / 2, y, "everything else", ha="center", va="center",
                  color=SOFT, fontsize=9)
    start, end = result.solid_volume, result.liquid_volume
    axis.barh(0, end - start, left=start, height=0.5, color=ORANGE, edgecolor="#878787", lw=1)
    axis.text((start + end) / 2, -0.38, f"grows {result.growth:.1f} L", ha="center", va="top")
    axis.set(yticks=[1, 0], yticklabels=["Solid", "Liquid"], xlabel="Litres", ylim=(-0.8, 1.4),
             xlim=(0, result.volume * 1.02))
    axis.grid(visible=False)
    axis.spines["left"].set_visible(False)
    axis.tick_params(axis="y", length=0, labelcolor=INK)
    save(figure, "growth.svg")


if __name__ == "__main__":
    IMAGES.mkdir(exist_ok=True)
    for draw in (heat_flow, melting_curves, one_cycle, what_sets_what, database, growth):
        draw()
