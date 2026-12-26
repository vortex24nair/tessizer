"""Sizing and ranking of PCM thermal stores."""

import csv
from dataclasses import dataclass, field, replace
from math import ceil, isfinite, pi
from typing import Callable, Optional, Union

from . import heat
from .materials import ATMOSPHERE, MATERIALS, PCM, at, find

RISK_LEVELS = ("low", "medium", "high")
RISK_SCORE = {"low": 1.0, "medium": 0.6, "high": 0.2}
WEIGHTS = {"volume": 0.5, "heat_transfer": 0.3, "risk": 0.2}
WATER_CP = 4.19  # kJ/kg K

Setting = Union[float, Callable]


def cylinder(c):
    """Surface in m2 of a cylinder as tall as it is wide."""
    return 1.5 * pi * (4 * c.volume / pi) ** (2 / 3)


class MissingProperty(ValueError):
    """A function needed a property that the material doesn't have."""


@dataclass
class Conditions:
    """What a function is told when it is used as a setting.

    Only the values that apply are filled in. The rest are None.
    """
    store: "Store"
    pcm: Optional[PCM] = None                   # None for the water tank

    # Heat transfer
    process: Optional[str] = None               # "charging" or "discharging"
    melting: Optional[bool] = None              # False when it is freezing
    changed: Optional[float] = None             # share that has changed phase, 0 to 1
    pcm_temperature: Optional[float] = None     # C
    fluid_temperature: Optional[float] = None   # C, the source or delivery temperature
    difference: Optional[float] = None          # C between the PCM and the fluid

    # Leaks through the wall
    stage: Optional[str] = None                 # "charging", "waiting" or "discharging"
    hour: Optional[float] = None                # 0 when charging ends, negative before
    temperature: Optional[float] = None         # C inside the store
    ambient: Optional[float] = None             # C
    volume: Optional[float] = None              # m3 of the whole store
    surface: Optional[float] = None             # m2
    mass: Optional[float] = None                # kg

    @property
    def conductivity(self):
        """W/m K of the phase that is growing: liquid if melting, solid if not."""
        k = self.pcm.k_liquid if self.melting else self.pcm.k_solid
        if k is None:
            raise MissingProperty(f"{self.pcm.name} has no published conductivity")
        change = self.pcm.melts if self.melting else self.pcm.freezing_point
        return at(k, (self.fluid_temperature + change) / 2)


@dataclass(frozen=True)
class Result:
    """One PCM, sized or tested in a store."""
    pcm: PCM
    mass: float                       # kg of PCM
    volume: float                     # L, the whole store
    solid_volume: float               # L of PCM when all of it is solid
    liquid_volume: float              # L of PCM when all of it is liquid
    energy: float                     # kJ delivered, after losses
    waiting_loss: float               # kJ leaked in each stage
    discharging_loss: float
    charging_loss: Optional[float]    # None if the heat exchanger isn't known
    charging_energy: Optional[float]  # kJ the source moves, its leaks included
    phase_change: float               # share of the PCM that changes phase
    tank_temperature: float           # C when discharging starts
    pressure: float                   # kPa
    discharge_hours: Optional[float]
    charge_hours: Optional[float]
    ua_discharge: Optional[float]     # W/K that gives those hours
    ua_charge: Optional[float]
    area: Optional[float]             # m2, None unless overall_u is known
    delivery: float                   # C, the delivery and source temperatures
    source: float                     # that these figures are for
    fits: bool = True                 # False if the temperatures had to be changed
    change: str = ""                  # what had to be changed
    score: Optional[float] = None
    temperature_change: float = 0     # C, delivery and source changes added together
    rounds: Optional[int] = None      # how often the sizing was repeated

    @property
    def name(self):
        return self.pcm.name

    @property
    def growth(self):
        """L the PCM grows by when all of it melts. Negative if it shrinks, like ice."""
        return self.liquid_volume - self.solid_volume

    @property
    def power(self):
        """Average discharge power in kW."""
        return self.energy / self.discharge_hours / 3600 if self.discharge_hours else None

    @property
    def loss(self):
        """kJ leaked while waiting and discharging, which the PCM has to make up."""
        return self.waiting_loss + self.discharging_loss

    @property
    def ua(self):
        """The larger of the two UA values, in W/K."""
        if self.ua_discharge is None:
            return None
        return max(self.ua_discharge, self.ua_charge)

    def as_dict(self):
        return {
            "name": self.name,
            "fits": self.fits,
            "score": self.score,
            "melts": self.pcm.melts,
            "freezes": self.pcm.freezes,
            "mass": self.mass,
            "volume": self.volume,
            "solid_volume": self.solid_volume,
            "liquid_volume": self.liquid_volume,
            "growth": self.growth,
            "ua_discharge": self.ua_discharge,
            "ua_charge": self.ua_charge,
            "area": self.area,
            "energy": self.energy,
            "power": self.power,
            "loss": self.loss,
            "waiting_loss": self.waiting_loss,
            "discharging_loss": self.discharging_loss,
            "charging_loss": self.charging_loss,
            "charging_energy": self.charging_energy,
            "phase_change": self.phase_change,
            "tank_temperature": self.tank_temperature,
            "pressure": self.pressure,
            "discharge_hours": self.discharge_hours,
            "charge_hours": self.charge_hours,
            "risk": self.pcm.risk,
            "change": self.change,
            "note": self.pcm.note,
            "reference": self.pcm.reference,
            "citation": self.pcm.citation,
        }

    def __str__(self):
        rows = [
            ("PCM mass", self.mass, ".0f", "kg"),
            ("Store volume", self.volume, ".0f", "L"),
            ("PCM as solid", self.solid_volume, ".1f", "L"),
            ("PCM as liquid", self.liquid_volume, ".1f", "L"),
            ("Growth, melting", self.growth, "+.1f", "L"),
            ("Changes phase", self.phase_change * 100, ".0f", "%"),
            ("Energy", self.energy, ",.0f", "kJ"),
            ("Waiting loss", self.waiting_loss, ",.0f", "kJ"),
            ("Discharge loss", self.discharging_loss, ",.0f", "kJ"),
            ("Charging loss", self.charging_loss, ",.0f", "kJ"),
            ("Energy to charge", self.charging_energy, ",.0f", "kJ"),
            ("Average power", self.power, ".1f", "kW"),
            ("Discharge time", self.discharge_hours, ".1f", "h"),
            ("Charge time", self.charge_hours, ".1f", "h"),
            ("UA, discharging", self.ua_discharge, ".0f", "W/K"),
            ("UA, charging", self.ua_charge, ".0f", "W/K"),
            ("Exchanger area", self.area, ".1f", "m2"),
        ]
        lines = [self.name]
        lines += [f"  {label:<17}{value:{style}} {unit}"
                  for label, value, style, unit in rows if value is not None]
        if self.change:
            lines.append(f"  {'Only works if':<17}{self.change}")
        if self.pcm.note:
            lines.append(f"  {'Note':<17}{self.pcm.note}")
        for name in self.pcm.your_values:
            value = getattr(self.pcm, name)
            shown = (f"{value:g}" if isinstance(value, (int, float))
                     else "none" if value is None else "your own")
            lines.append(f"  {'Your value':<17}{name} = {shown}")
        for filled in self.pcm.assumed:
            lines.append(f"  {'Assumed':<17}{filled}")
        lines.append(f"  {'Source':<17}{self.pcm.reference or 'not given'} ({self.pcm.source})")
        return "\n".join(lines)


class Results(list):
    """A list of Result objects that prints as a table.

    `skipped` names materials that couldn't be worked out, because one of your
    functions needed a property they don't have.
    """

    def __init__(self, results=(), skipped=()):
        super().__init__(results)
        self.skipped = list(skipped)

    def to_dicts(self):
        return [result.as_dict() for result in self]

    def to_csv(self, path):
        if not self:
            raise ValueError("there are no results to save")
        with open(path, "w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, list(self[0].as_dict()))
            writer.writeheader()
            writer.writerows(self.to_dicts())

    def __getitem__(self, index):
        item = super().__getitem__(index)
        return Results(item, self.skipped) if isinstance(index, slice) else item

    def __str__(self):
        if not self:
            return "No materials found" + self._skipped_note()
        areas = any(r.area is not None for r in self)
        last = "m2" if areas else "UA W/K"
        lines = [f"{'Material':<34}{'Score':>6}{'Melts':>8}{'Freezes':>9}"
                 f"{'kg':>8}{'Litres':>8}{'Growth':>8}{last:>8}  Change needed"]
        for r in self:
            score = "" if r.score is None else f"{r.score:.0f}"
            size = f"{r.area:.1f}" if areas else f"{r.ua:.0f}"
            lines.append(f"{r.name:<34}{score:>6}{r.pcm.melts:>8g}"
                         f"{r.pcm.freezing_point:>9g}{r.mass:>8.0f}{r.volume:>8.0f}{r.growth:>+8.1f}"
                         f"{size:>8}  {r.change or 'none'}")
        return "\n".join(lines) + self._skipped_note()

    def _skipped_note(self):
        if not self.skipped:
            return ""
        return (f"\n{len(self.skipped)} materials left out, as they are missing a "
                "property your function needs")


SETTINGS = {
    "margin": ("C", "smallest gap between the PCM and each fluid"),
    "melt_fraction": ("", "f, share of the PCM that takes part in the phase change"),
    "packing": ("", "phi, share of the store filled with PCM"),
    "pressure": ("kPa", "absolute pressure of the PCM, moves the melting point"),
    "overall_u": ("W/m2 K", "fluid to PCM; without it you get UA instead of area"),
    "temperature_difference": ("C", "between PCM and fluid, drives the heat transfer"),
    "insulation": ("W/m2 K", "heat transfer through the store wall"),
    "ambient": ("C", "temperature around the store"),
    "surface": ("m2", "outside surface of the store"),
    "leak": ("W", "through the wall; worked out from the three above if not given"),
}

SETTLED = ("mass", "volume", "loss", "energy")   # kg, L, kJ, kJ


@dataclass(frozen=True)
class Store:
    """What a thermal store has to do. Temperatures are in C, energy in kJ.

    Everything in SETTINGS can be a number or a function. A function gets one
    argument, a Conditions object, and returns a number in the units shown there.

    `overrides` replaces database values in this store only, for example
    {"SP58": {"latent_heat": 225}}.

    `tolerance` says when the sizing has settled. A number is absolute, text such as
    "0.1%" is relative, and a dictionary sets mass (kg), volume (L), loss (kJ) or
    energy (kJ) one by one, for example {"mass": 0.1, "loss": "1%"}.
    """
    mode: str                         # "heating" or "cooling"
    delivery: float                   # temperature you need
    energy: float                     # useful energy per discharge
    hours: float                      # discharge time
    source: Optional[float] = None    # temperature it is charged at
    charge_hours: float = 8
    hold_hours: float = 12            # wait between charging and discharging
    ambient: Setting = 20
    margin: Setting = 5
    melt_fraction: Setting = 0.9
    packing: Setting = 0.7
    insulation: Setting = 0.3
    overall_u: Optional[Setting] = None
    temperature_difference: Optional[Setting] = None
    surface: Setting = cylinder
    leak: Optional[Setting] = None
    pressure: Setting = ATMOSPHERE
    overrides: Optional[dict] = None
    tolerance: Union[float, str, dict] = "0.0001%"
    max_rounds: int = 500
    source_assumed: bool = field(init=False, default=False)
    _saved: dict = field(init=False, default=None, repr=False, compare=False)

    def __post_init__(self):
        object.__setattr__(self, "_saved", {"tolerance": self._read_tolerance()})
        if self.mode not in ("heating", "cooling"):
            raise ValueError("mode must be 'heating' or 'cooling'")
        if min(self.energy, self.hours, self.charge_hours) <= 0:
            raise ValueError("energy, hours and charge_hours must be above zero")
        if self.hold_hours < 0:
            raise ValueError("hold_hours can't be negative")
        if self.max_rounds < 1:
            raise ValueError("max_rounds must be at least 1")
        for name in SETTINGS:
            setting = getattr(self, name)
            if setting is not None and not callable(setting):
                self._allowed(name, setting)

        if self.source is None:
            step = -20 if self.cooling else 20
            object.__setattr__(self, "source", self.delivery + step)
            object.__setattr__(self, "source_assumed", True)
        elif self.cooling and self.source >= self.delivery:
            raise ValueError("for cooling, the source must be colder than the delivery")
        elif not self.cooling and self.source <= self.delivery:
            raise ValueError("for heating, the source must be hotter than the delivery")

    def assumptions(self):
        """Text listing every setting and its current value."""
        lines = []
        for name, (unit, meaning) in SETTINGS.items():
            setting = getattr(self, name)
            if callable(setting):
                shown = getattr(setting, "__name__", "function")
                shown = "your function" if shown == "<lambda>" else shown + "()"
            else:
                shown = "not set" if setting is None else str(setting)
            unit = f" ({unit})" if unit else ""
            lines.append(f"{name:<24}{shown:<15}{meaning}{unit}")
        lines.append(f"{'tolerance':<24}{str(self.tolerance):<15}when the sizing has settled")
        return "\n".join(lines)

    # Reading settings

    @staticmethod
    def _allowed(name, number):
        """Check a setting, whether it was typed in or returned by a function."""
        try:
            number = float(number)
        except (TypeError, ValueError):
            raise ValueError(f"{name} must be a number, not {number!r}") from None
        if not isfinite(number):
            raise ValueError(f"{name} must be a finite number")
        if name in ("melt_fraction", "packing") and not 0 < number <= 1:
            raise ValueError(f"{name} must be above 0 and no more than 1, not {number:g}")
        if name in ("insulation", "leak") and number < 0:
            raise ValueError(f"{name} can't be negative")
        if name in ("margin", "overall_u", "temperature_difference", "surface",
                    "pressure") and number <= 0:
            raise ValueError(f"{name} must be above zero, not {number:g}")
        return number

    def _get(self, name, conditions):
        setting = getattr(self, name)
        if callable(setting):
            return self._allowed(name, setting(conditions))
        return setting

    def _read_tolerance(self):
        """{name: (limit, whether it is relative)}"""
        given = self.tolerance
        if not isinstance(given, dict):
            given = {name: given for name in SETTLED}
        if not given:
            raise ValueError("tolerance is empty")
        limits = {}
        for name, limit in given.items():
            if name not in SETTLED:
                raise ValueError(f"tolerance can be set for {', '.join(SETTLED)}, not {name!r}")
            relative = isinstance(limit, str)
            try:
                number = float(limit.strip().rstrip("%")) / 100 if relative else float(limit)
            except (TypeError, ValueError):
                number = 0
            if (relative and not limit.strip().endswith("%")) or not number > 0:
                raise ValueError(f"tolerance for {name} must be a number above zero, or text "
                                 f"like '0.1%', not {limit!r}")
            limits[name] = (number, relative)
        return limits

    @property
    def cooling(self):
        return self.mode == "cooling"

    @property
    def melting_range(self):
        """The PCM has to freeze above the first value and melt below the second."""
        return self._range_for(None)

    def _range_for(self, pcm):
        margin = self._get("margin", Conditions(self, pcm))
        cold, hot = sorted((self.delivery, self.source))
        return cold + margin, hot - margin

    # Choosing a material

    def best(self, **filters):
        """The best material, or the closest one if nothing fits."""
        ranked = self.rank(**filters)
        return ranked[0] if ranked else None

    def fits(self, **filters):
        """Materials that work at these temperatures."""
        ranked = self.rank(**filters)
        return Results((r for r in ranked if r.fits), ranked.skipped)

    def near(self, count=5, **filters):
        """The closest materials that would need a change in temperature."""
        ranked = self.rank(**filters)
        return Results((r for r in ranked if not r.fits), ranked.skipped)[:count]

    def rank(self, max_volume=None, max_mass=None, max_risk="high", brand=None,
             sort="score", materials=None, weights=None, score=None):
        """Every material, best first. The ones that fit always come before the rest.

        Sort by score, volume, mass, area, ua or loss. To score them your own way, pass
        a function that takes a Result and returns a number, where higher is better.
        """
        if max_risk not in RISK_LEVELS:
            raise ValueError("max_risk must be low, medium or high")
        if sort not in ("score", "volume", "mass", "area", "ua", "loss"):
            raise ValueError("sort must be score, volume, mass, area, ua or loss")

        if sort == "area" and self.overall_u is None:
            raise ValueError("set overall_u to sort by area, or sort by ua")

        results, skipped = self._score(MATERIALS if materials is None else materials,
                                       weights or WEIGHTS, score)
        allowed = RISK_LEVELS[:RISK_LEVELS.index(max_risk) + 1]
        kept = [
            r for r in results
            if r.pcm.risk in allowed
            and (max_volume is None or r.volume <= max_volume)
            and (max_mass is None or r.mass <= max_mass)
            and (brand is None or brand.lower() in r.name.lower())
        ]
        if sort == "score":
            kept.sort(key=lambda r: (not r.fits, -r.score))
        else:
            kept.sort(key=lambda r: (not r.fits, getattr(r, sort)))
        return Results(kept, skipped)

    # Working with one material

    def size(self, pcm, **values):
        """How much of this PCM the job needs.

        Extra values replace those in the database, as in size("SP58", latent_heat=225).
        """
        return self._size(self._prepare(pcm, values))

    def _size(self, pcm):
        tank = _Tank(self, self._checked(pcm))

        def losses(mass):
            waiting = tank.waiting_loss(mass)
            return waiting, tank.discharging_loss(mass, waiting)

        mass, waiting, discharging, rounds = self._settle(
            pcm.name, tank.stored, tank.volume, losses)
        if self.overall_u is None:
            return tank.result(mass, waiting, discharging, rounds=rounds)
        area = max(tank.area(mass, "discharging", self.hours, waiting),
                   tank.area(mass, "charging", self.charge_hours))
        return tank.result(mass, waiting, discharging, area=area, rounds=rounds)

    def performance(self, pcm, mass, area=None, ua=None, **values):
        """What a store with this much PCM (kg) delivers.

        Give the heat exchanger as an area (m2, needs overall_u) or as UA (W/K).
        Without either you get the energy but not the time or power. The energy
        of the Store isn't used here. Extra values replace those in the database.
        """
        if mass <= 0:
            raise ValueError("mass must be above zero")
        if area is not None and ua is not None:
            raise ValueError("give area or ua, not both")
        if area is not None and self.overall_u is None:
            raise ValueError("set overall_u on the Store to use an area, or give ua instead")
        if (area is not None and area <= 0) or (ua is not None and ua <= 0):
            raise ValueError("area and ua must be above zero")
        tank = _Tank(self, self._checked(self._prepare(pcm, values)))
        waiting = tank.waiting_loss(mass)
        discharging = tank.discharging_loss(mass, waiting, area, ua)
        return tank.result(mass, waiting, discharging, area=area, ua=ua,
                           timed=area is not None or ua is not None)

    def water_tank(self):
        """Litres of water for the same job, or None if water isn't practical."""
        cold, hot = sorted((self.delivery, self.source))
        cold = max(cold, 4)
        margin = self._get("margin", Conditions(self))
        usable = hot - cold - margin
        if hot > 95 or usable <= 0:
            return None
        ends = (cold + margin, hot) if self.cooling else (hot - margin, cold)
        states = [heat.State(0, ends[0], 0), heat.State(WATER_CP * usable, ends[1], 0)]

        def losses(mass):
            leak = self._leaks(None, states, mass / 1000, mass)
            waiting = heat.wait(states, leak("waiting"), mass, self._periods())
            later = leak("discharging")
            ambient = self._ambient("discharging")
            average = (later(0, ambient) + later(1, ambient)) / 2
            return waiting, average * self.hours * 3.6

        try:
            return self._settle("water", states[-1].heat, lambda mass: mass / 1000, losses)[0]
        except ValueError:
            return None

    def _settle(self, name, stored, volume, losses):
        """Repeat the sizing until the tolerance is met.

        A bigger store leaks more, so it needs more PCM, which makes it bigger again.
        """
        mass, before = self.energy / stored, None
        for rounds in range(1, self.max_rounds + 1):
            waiting, discharging = losses(mass)
            loss = waiting + discharging
            now = {"mass": mass, "volume": volume(mass) * 1000, "loss": loss,
                   "energy": mass * stored - loss}
            if not isfinite(loss):
                break
            if before is not None and self._settled(now, before):
                return mass, waiting, discharging, rounds
            before = now
            mass = (self.energy + loss) / stored
            if not isfinite(mass) or mass > 1e15:
                break
        raise ValueError(f"{name} didn't settle in {self.max_rounds} rounds. It may lose heat "
                         "faster than adding more makes up for, or the tolerance is too tight")

    def _settled(self, now, before):
        for name, (limit, relative) in self._saved["tolerance"].items():
            compare = self.energy if name == "energy" else before[name]
            if abs(now[name] - compare) > (limit * abs(now[name]) if relative else limit):
                return False
        return True

    # The physics

    def _prepare(self, pcm, values=None):
        """Look a material up, put your values in, and set the pressure."""
        if isinstance(pcm, str):
            pcm = find(pcm)
        if "overrides" not in self._saved:
            self._saved["overrides"] = {find(name).name: changes for name, changes
                                        in (self.overrides or {}).items()}
        changes = {**self._saved["overrides"].get(pcm.name, {}), **(values or {})}
        if changes:
            pcm = pcm.change(**changes)
        return pcm.at_pressure(self._get("pressure", Conditions(self, pcm)))

    def _works_with(self, pcm):
        low, high = self._range_for(pcm)
        return (pcm.freezing_point >= low - 1e-9 and pcm.melts <= high + 1e-9
                and self._safe_source(pcm, self.source) == self.source)

    def _safe_source(self, pcm, source):
        """The source, or the highest temperature the PCM can take if that is lower."""
        if self.cooling or pcm.max_temperature is None:
            return source
        return min(source, pcm.max_temperature)

    def _checked(self, pcm):
        if not self._works_with(pcm):
            low, high = self._range_for(pcm)
            if self._safe_source(pcm, self.source) != self.source:
                raise ValueError(f"{pcm.name} shouldn't go above {pcm.max_temperature:g} C, "
                                 f"but the source is {self.source:g} C")
            raise ValueError(f"{pcm.name} melts at {pcm.melts:g} C and freezes at "
                             f"{pcm.freezing_point:g} C. It has to stay between "
                             f"{low:g} and {high:g} C")
        return pcm

    def _ambients(self, stage):
        """Ambient temperatures through a stage, at least one an hour."""
        if stage not in self._saved:
            start, hours = {"charging": (-self.charge_hours, self.charge_hours),
                            "waiting": (0, self.hold_hours),
                            "discharging": (self.hold_hours, self.hours)}[stage]
            steps = max(24, ceil(hours)) if callable(self.ambient) else 1
            self._saved[stage] = [
                self._get("ambient", Conditions(self, stage=stage,
                                                hour=start + (i + 0.5) * hours / steps))
                for i in range(steps)]
        return self._saved[stage]

    def _ambient(self, stage):
        """Average ambient temperature in a stage."""
        values = self._ambients(stage)
        return sum(values) / len(values)

    def _periods(self):
        """The wait as a list of (hours, ambient), 500 at the most."""
        if self.hold_hours == 0:
            return []
        if "periods" not in self._saved:
            values = self._ambients("waiting")
            size = ceil(len(values) / 500)
            groups = [values[i:i + size] for i in range(0, len(values), size)]
            self._saved["periods"] = [
                (self.hold_hours * len(group) / len(values), sum(group) / len(group))
                for group in groups]
        return self._saved["periods"]

    def _leaks(self, pcm, states, volume, mass):
        """For each stage, a function that gives the W through the wall at a state.

        It uses the temperature of the tank at that moment, not the melting point.
        """
        c = Conditions(self, pcm, volume=volume, mass=mass)
        c.surface = self._get("surface", c)
        sign = -1 if self.cooling else 1
        simple = self.leak is None and not callable(self.insulation)
        middle = {"charging": -self.charge_hours / 2, "waiting": self.hold_hours / 2,
                  "discharging": self.hold_hours + self.hours / 2}

        def for_stage(stage, states=states):
            def leak(i, ambient):
                gap = max(sign * (states[i].temperature - ambient), 0)
                if simple:
                    return self.insulation * c.surface * gap
                c.stage, c.hour = stage, middle[stage]
                c.temperature, c.ambient = states[i].temperature, ambient
                if self.leak is not None:
                    return self._get("leak", c)
                return self._get("insulation", c) * c.surface * gap
            return leak
        return for_stage

    # Ranking

    def _adapted_to(self, pcm):
        """This store with the smallest temperature change that lets the PCM work."""
        if self._works_with(pcm):
            return self
        margin = self._get("margin", Conditions(self, pcm))
        if self.cooling:
            return replace(self,
                           delivery=max(self.delivery, pcm.fully_melted + margin),
                           source=min(self.source, pcm.fully_frozen - margin))
        return replace(self,
                       delivery=min(self.delivery, pcm.fully_frozen - margin),
                       source=self._safe_source(
                           pcm, max(self.source, pcm.fully_melted + margin)))

    def _change(self, other):
        parts = []
        if other.source != self.source:
            parts.append(f"charged at {round(other.source, 1):g} C")
        if other.delivery != self.delivery:
            parts.append(f"delivering {round(other.delivery, 1):g} C")
        return ", ".join(parts)

    def _score(self, materials, weights, score):
        """Score each material out of 100.

        Volume and heat exchanger size are compared with the best material that fits.
        The score then drops with the temperature change needed. A change in delivery
        counts double, since that is what was asked for.
        """
        sized, skipped = [], []
        for pcm in materials:
            pcm = self._prepare(pcm)
            other = self._adapted_to(pcm)
            try:
                sized.append((other, other._size(pcm)))
            except MissingProperty:
                skipped.append(pcm.name)
        if not sized:
            return [], skipped
        compare = [r for other, r in sized if other is self] or [r for _, r in sized]
        volume = min(r.volume for r in compare)

        def exchanger(r):
            return r.ua if r.area is None else r.area

        smallest = min(exchanger(r) for r in compare)

        results = []
        for other, r in sized:
            quality = (weights["volume"] * min(volume / r.volume, 1)
                       + weights["heat_transfer"] * min(smallest / exchanger(r), 1)
                       + weights["risk"] * RISK_SCORE[r.pcm.risk]) / sum(weights.values())
            miss = (abs(other.source - self.source)
                    + 2 * abs(other.delivery - self.delivery))
            r = replace(r, fits=other is self, change=self._change(other),
                        score=100 * quality / (1 + miss / 10),
                        temperature_change=abs(other.source - self.source)
                        + abs(other.delivery - self.delivery))
            results.append(replace(r, score=score(r)) if score else r)
        return results, skipped


class _Tank:
    """One PCM in one store: its paths, its heat exchanger and its leaks."""

    def __init__(self, store, pcm):
        self.store, self.pcm = store, pcm
        low, high = store._range_for(pcm)
        about = Conditions(store, pcm)
        fraction = store._get("melt_fraction", about)
        self.packing = store._get("packing", about)
        fine = callable(store.overall_u) or callable(store.temperature_difference)

        cold, hot = heat.end_shares(pcm, low, high)
        self.phase_change = fraction * (hot - cold)
        self.states, self.push, self.pull = {}, {}, {}
        for process in ("charging", "discharging"):
            melting = (process == "charging") != store.cooling
            states = heat.path(pcm, low, high, melting, fraction, store.cooling, fine)
            self.states[process] = states
            self._measure(process, melting, states)
        self.stored = self.states["discharging"][-1].heat

    def _measure(self, process, melting, states):
        """Heat flow the fluid drives at each state, per W/K and per m2."""
        store = self.store
        fluid = store.source if process == "charging" else store.delivery
        c = Conditions(store, self.pcm, process=process, melting=melting,
                       fluid_temperature=fluid)
        differences, per_area = [], []   # W per W/K, and W per m2
        for state in states:
            c.pcm_temperature, c.changed = state.temperature, state.changed
            c.difference = abs(state.temperature - fluid)
            if store.temperature_difference is not None:
                c.difference = store._get("temperature_difference", c)
            differences.append(c.difference)
            if store.overall_u is not None:
                per_area.append(store._get("overall_u", c) * c.difference)
        self.push[process], self.pull[process] = differences, per_area

    def volume(self, mass):
        """m3, including everything that isn't PCM."""
        return mass / self.pcm.density / self.packing

    def _leak(self, stage, mass):
        states = self.states["charging" if stage == "charging" else "discharging"]
        return self.store._leaks(self.pcm, states, self.volume(mass), mass)(stage)

    def _leaks(self, stage, mass):
        leak, ambient = self._leak(stage, mass), self.store._ambient(stage)
        return [leak(i, ambient) for i in range(len(self.states[stage]))]

    def waiting_loss(self, mass):
        return heat.wait(self.states["discharging"], self._leak("waiting", mass), mass,
                         self.store._periods())

    def _go(self, process, push, size, mass, start):
        return heat.exchange(self.states[process], push[process], self._leaks(process, mass),
                             size, mass, start, leak_helps=process == "discharging")

    def _exchanger(self, process, push, mass, hours, start):
        return heat.exchanger_for(self.states[process], push[process],
                                  self._leaks(process, mass), mass, hours, start,
                                  leak_helps=process == "discharging")

    def area(self, mass, process, hours, lost=0):
        return self._exchanger(process, self.pull, mass, hours, lost / mass)

    def discharging_loss(self, mass, waiting, area=None, ua=None):
        """kJ, over the hours asked for unless the heat exchanger is given."""
        start = waiting / mass
        leaks = self._leaks("discharging", mass)
        if start >= self.stored:
            return leaks[-1] * self.store.hours * 3.6
        push, size = (self.pull, area) if area is not None else (self.push, ua)
        if size is None:
            size = self._exchanger("discharging", push, mass, self.store.hours, start)
            if size == 0:
                return sum(leaks) / len(leaks) * self.store.hours * 3.6
        return self._go("discharging", push, size, mass, start)[1]

    def result(self, mass, waiting, discharging, area=None, ua=None, timed=True, rounds=None):
        store, stored = self.store, mass * self.stored
        waiting = min(waiting, stored)
        discharging = min(discharging, stored - waiting)
        start = waiting / mass
        hours = {"discharging": store.hours, "charging": store.charge_hours}
        needed = dict.fromkeys(hours)
        charging_loss = None
        if not timed:
            hours = dict.fromkeys(hours)
        else:
            for process, begin in (("discharging", start), ("charging", 0)):
                if area is not None:
                    hours[process] = self._go(process, self.pull, area, mass, begin)[0]
                elif ua is not None:
                    hours[process] = self._go(process, self.push, ua, mass, begin)[0]
                if not isfinite(hours[process]):
                    raise ValueError(f"{self.pcm.name}: this heat exchanger is too small to "
                                     "keep up with the leaks while charging")
                needed[process] = ua or (self._exchanger(
                    process, self.push, mass, hours[process], begin) if hours[process] else 0)
            push, size = ((self.pull, area) if area is not None
                          else (self.push, needed["charging"]))
            charging_loss = self._go("charging", push, size, mass, 0)[1]
        return Result(
            pcm=self.pcm,
            mass=mass,
            volume=self.volume(mass) * 1000,
            solid_volume=mass / at(self.pcm.rho_solid, self.pcm.melts) * 1000,
            liquid_volume=mass / at(self.pcm.rho_liquid, self.pcm.melts) * 1000,
            energy=stored - waiting - discharging,
            waiting_loss=waiting,
            discharging_loss=discharging,
            charging_loss=charging_loss,
            charging_energy=None if charging_loss is None else stored + charging_loss,
            phase_change=self.phase_change,
            tank_temperature=heat.temperature_after(self.states["discharging"], start),
            pressure=store._get("pressure", Conditions(store, self.pcm)),
            discharge_hours=hours["discharging"],
            charge_hours=hours["charging"],
            ua_discharge=needed["discharging"],
            ua_charge=needed["charging"],
            area=area,
            delivery=store.delivery,
            source=store.source,
            rounds=rounds,
        )
