"""Material data. Each PCM names the source its values came from."""

import csv
from dataclasses import dataclass, field, replace
from typing import Callable, Optional, Union

from .curves import CURVES

SAME = 1e-7            # C, temperatures closer than this count as equal
ATMOSPHERE = 101.325   # kPa, the pressure the database values are for

Property = Union[float, Callable]   # a number, or a function of temperature in C


def at(value, temperature):
    """The value of a property at a temperature."""
    return value(temperature) if callable(value) else value


UNITS = {
    "name": "", "melts": "C", "freezes": "C", "latent_heat": "kJ/kg",
    "cp_solid": "kJ/kg K", "cp_liquid": "kJ/kg K", "k_solid": "W/m K",
    "k_liquid": "W/m K", "rho_solid": "kg/m3", "rho_liquid": "kg/m3",
    "source": "", "reference": "", "note": "", "risk": "low, medium or high",
    "max_temperature": "C", "melting_slope": "C per MPa",
    "melts_start": "C", "melts_end": "C", "freezes_start": "C", "freezes_end": "C",
}
PAIRS = (("cp_solid", "cp_liquid"), ("k_solid", "k_liquid"))

# Largest and smallest believable values, to catch the wrong units.
LIMITS = {
    "latent_heat": (5, 2000), "cp_solid": (0.1, 15), "cp_liquid": (0.1, 15),
    "k_solid": (0.01, 500), "k_liquid": (0.01, 500),
    "rho_solid": (50, 20000), "rho_liquid": (50, 20000),
}


def glide(start, end):
    """A curve that melts evenly from one temperature to another."""
    return ((start, 0), (end, 1))


def lever_rule(composition, solidus, liquidus, points=60):
    """Melting curve of a mixture, read off its phase diagram.

    `solidus` and `liquidus` are lists of (temperature, composition) that give the
    composition of the solid and of the liquid at each temperature. The liquid share
    is (composition - solid) / (liquid - solid). If the mixture starts to melt at a
    eutectic, start both lists at the eutectic temperature.
    """
    start = max(min(solidus)[0], min(liquidus)[0])
    end = min(max(solidus)[0], max(liquidus)[0])
    curve = []
    for i in range(points + 1):
        temperature = start + (end - start) * i / points
        solid = _read(sorted(solidus), temperature)
        liquid = _read(sorted(liquidus), temperature)
        if abs(liquid - solid) < 1e-12:
            continue
        share = (composition - solid) / (liquid - solid)
        if not curve and share > 1:
            raise ValueError("this mixture is already liquid where the diagram starts. Check "
                             "that solidus and liquidus aren't swapped")
        share = min(max(share, 0), 1)
        if not curve and share > 0:
            curve.append((temperature, 0))
        if share > 0 or not curve:
            curve.append((temperature, share))
        else:
            curve[-1] = (temperature, share)
        if share == 1:
            return tuple(curve)
    raise ValueError("the liquidus never reaches this composition, so it never fully melts")


def _read(points, temperature):
    """Straight line between points in order of temperature."""
    if temperature <= points[0][0]:
        return points[0][1]
    for (t1, y1), (t2, y2) in zip(points, points[1:]):
        if t1 <= temperature <= t2 and t2 > t1:
            return y1 + (y2 - y1) * (temperature - t1) / (t2 - t1)
    return points[-1][1]


def _temperature_at(curve, share):
    """Temperature where a curve reaches this liquid share."""
    for (t1, x1), (t2, x2) in zip(curve, curve[1:]):
        if x1 <= share <= x2 and x2 > x1:
            return t1 + (t2 - t1) * (share - x1) / (x2 - x1)
    return curve[-1][0]


def _shift(curve, amount):
    return None if curve is None else tuple((t + amount, x) for t, x in curve)


@dataclass(frozen=True)
class PCM:
    """A phase change material.

    You need a name, melting point, latent heat and the density of both the solid and
    the liquid. The rest is optional. Anything filled in for you is listed in `assumed`.

    A material that melts over a range of temperatures can have a `melting_curve` and
    a `freezing_curve`. Each is a list of (temperature, liquid share) points. `melts`
    and `freezes` are then the temperatures where half of it has changed phase.
    """
    name: str
    melts: float = None                # C
    freezes: Optional[float] = None    # C
    latent_heat: float = None          # kJ/kg at the melting point, no sensible heat
    cp_solid: Property = None          # kJ/kg K
    cp_liquid: Property = None
    k_solid: Property = None           # W/m K, only used by your own functions
    k_liquid: Property = None
    rho_solid: Property = None         # kg/m3
    rho_liquid: Property = None
    source: str = "user"               # one or more keys of SOURCES
    reference: str = ""                # datasheet and access date, or table in the paper
    note: str = ""
    risk: str = "low"                  # low, medium or high; our own rating, not sourced
    max_temperature: Optional[float] = None   # C, highest it can safely reach
    melting_curve: Optional[tuple] = None
    freezing_curve: Optional[tuple] = None
    melting_slope: Optional[float] = None     # C per MPa, estimated if not given
    your_values: tuple = field(default=(), compare=False)
    assumed: tuple = field(init=False, default=(), compare=False)
    _filled: tuple = field(init=False, default=(), compare=False, repr=False)

    def __post_init__(self):
        for name in ("melting_curve", "freezing_curve"):
            curve = getattr(self, name)
            if curve is not None:
                object.__setattr__(self, name, self._checked_curve(name, curve))
        if self.melts is None:
            if self.melting_curve is None:
                raise ValueError(f"{self.name}: melts is missing")
            object.__setattr__(self, "melts", _temperature_at(self.melting_curve, 0.5))
        if self.freezes is None and self.freezing_curve is not None:
            object.__setattr__(self, "freezes", _temperature_at(self.freezing_curve, 0.5))
        if self.latent_heat is None:
            raise ValueError(f"{self.name}: latent_heat is missing")
        if self.rho_solid is None or self.rho_liquid is None:
            raise ValueError(f"{self.name}: give both rho_solid and rho_liquid, as the "
                             "volume changes when it melts")
        if self.risk not in ("low", "medium", "high"):
            raise ValueError(f"{self.name}: risk must be low, medium or high")
        for name, (low, high) in LIMITS.items():
            value = getattr(self, name)
            if value is None:
                continue
            if callable(value):
                if name == "latent_heat":
                    raise ValueError(f"{self.name}: latent_heat has to be a number")
                continue
            if not low <= value <= high:
                raise ValueError(f"{self.name}: {name} is {value:g}, which looks wrong. "
                                 f"It should be in {UNITS[name]}")

        assumed, filled = [], []
        if self.freezes is None:
            assumed.append("freezes at its melting point")
        for solid, liquid in PAIRS:
            for missing, given in ((solid, liquid), (liquid, solid)):
                if getattr(self, missing) is None and getattr(self, given) is not None:
                    object.__setattr__(self, missing, getattr(self, given))
                    assumed.append(f"{missing} is the same as {given}")
                    filled.append(missing)
        if self.cp_solid is None:
            object.__setattr__(self, "cp_solid", 0)
            object.__setattr__(self, "cp_liquid", 0)
            assumed.append("no sensible heat, as no specific heat was given")
            filled += ["cp_solid", "cp_liquid"]
        object.__setattr__(self, "assumed", tuple(assumed))
        object.__setattr__(self, "_filled", tuple(filled))

    def _checked_curve(self, name, curve):
        curve = tuple((float(t), float(x)) for t, x in curve)
        in_order = all(a[0] <= b[0] and a[1] <= b[1] for a, b in zip(curve, curve[1:]))
        if len(curve) < 2 or not in_order or curve[0][1] != 0 or curve[-1][1] != 1:
            raise ValueError(f"{self.name}: {name} must be (temperature, liquid share) "
                             "points that rise from a share of 0 to a share of 1")
        return curve

    def _copy(self, **values):
        """Like dataclasses.replace, but works out the filled-in values again."""
        return replace(self, **{**{name: None for name in self._filled}, **values})

    def change(self, **values):
        """A copy with some values replaced by yours. The database isn't touched.

        If you change `melts` or `freezes`, the curves move with them. Set
        melting_curve=None and freezing_curve=None for a single sharp temperature.
        """
        unknown = [name for name in values if name not in UNITS
                   and name not in ("melting_curve", "freezing_curve")]
        if unknown:
            raise ValueError(f"PCM has no value called {', '.join(unknown)}")
        yours = [name for name in values if name not in self.your_values]
        new = {}
        for point, curve in (("melts", "melting_curve"), ("freezes", "freezing_curve")):
            old = getattr(self, point)
            if values.get(point) is not None and curve not in values and old is not None:
                new[curve] = _shift(getattr(self, curve), values[point] - old)
            if values.get(curve) is not None and point not in values:
                new[point] = None
        new.update(values)
        return self._copy(**new, your_values=self.your_values + tuple(yours))

    # Melting and freezing

    def curve(self, melting):
        """Points of (temperature, liquid share), lowest temperature first."""
        if melting:
            return self.melting_curve or ((self.melts, 0), (self.melts, 1))
        if self.freezing_curve is not None:
            # A solid can't form above the melting point.
            return _shift(self.freezing_curve, self.freezing_point - self.freezes)
        return _shift(self.curve(True), self.freezing_point - self.melts)

    def liquid_share(self, temperature, melting):
        """Share that is liquid at a temperature, on the way up or on the way down."""
        points = self.curve(melting)
        if temperature < points[0][0] - SAME:
            return 0
        if temperature > points[-1][0] + SAME:
            return 1
        here = [x for t, x in points if abs(t - temperature) < SAME]
        if here:
            return max(here) if melting else min(here)
        return _read(points, temperature)

    @property
    def fully_melted(self):
        """C at which 95% has melted."""
        return _temperature_at(self.curve(True), 0.95)

    @property
    def fully_frozen(self):
        """C at which 95% has frozen."""
        return _temperature_at(self.curve(False), 0.05)

    # Pressure

    def pressure_slope(self):
        """C that the melting point moves per MPa.

        From the Clausius-Clapeyron equation, dT/dp = T x (change in volume) / latent
        heat. It is an estimate, as densities are rarely measured at the melting point.
        """
        if self.melting_slope is not None:
            return self.melting_slope
        expansion = 1 / at(self.rho_liquid, self.melts) - 1 / at(self.rho_solid, self.melts)
        return (self.melts + 273.15) * expansion / (self.latent_heat * 1000) * 1e6

    def at_pressure(self, pressure):
        """This material at another absolute pressure in kPa."""
        if abs(pressure - ATMOSPHERE) < 1e-9:
            return self
        shift = self.pressure_slope() * (pressure - ATMOSPHERE) / 1000
        remark = f"melting point moved by {shift:+.3f} C at {pressure:g} kPa"
        moved = self._copy(
            melts=self.melts + shift,
            freezes=None if self.freezes is None else self.freezes + shift,
            melting_curve=_shift(self.melting_curve, shift),
            freezing_curve=_shift(self.freezing_curve, shift))
        object.__setattr__(moved, "assumed", moved.assumed + (remark,))
        return moved

    @property
    def density(self):
        """The lighter phase, because the container has to hold it."""
        return min(at(self.rho_solid, self.melts), at(self.rho_liquid, self.melts))

    @property
    def energy_density(self):
        """Latent heat in kJ per litre."""
        return self.latent_heat * self.density / 1000

    @property
    def supercooling(self):
        """C between melting and freezing, or None if freezing isn't known."""
        return None if self.freezes is None else max(self.melts - self.freezes, 0)

    @property
    def freezing_point(self):
        if self.freezes is None:
            return self.melts
        return min(self.freezes, self.melts)

    @property
    def citation(self):
        return "; ".join(SOURCES.get(key, key) for key in self.source.split(", "))


def add(*pcms):
    """Add your own materials to the database until Python closes.

    One with the same name as an existing material replaces it.
    """
    for pcm in pcms:
        names = [other.name.lower() for other in MATERIALS]
        if pcm.name.lower() in names:
            MATERIALS[names.index(pcm.name.lower())] = pcm
        else:
            MATERIALS.append(pcm)


def load(path):
    """Read materials from a CSV file with one PCM per row.

    Column names are those of PCM. Units in brackets after a name are ignored, and
    so is the order. Blank cells count as not given.
    """
    with open(path, newline="", encoding="utf-8-sig") as file:
        text = file.read()
    first_line = text.split("\n", 1)[0]
    separator = max(",;\t", key=first_line.count)
    rows = list(csv.reader(text.splitlines(), delimiter=separator))
    if not rows:
        raise ValueError(f"{path} is empty")

    columns = [cell.split("(")[0].strip().lower().replace(" ", "_") for cell in rows[0]]
    unknown = [name for name in columns if name and name not in UNITS]
    if unknown:
        raise ValueError(f"unknown column {', '.join(unknown)}. Use: {', '.join(UNITS)}")

    pcms = []
    for number, row in enumerate(rows[1:], start=2):
        values = {name: cell.strip() for name, cell in zip(columns, row)
                  if name and cell.strip()}
        if not values:
            continue
        try:
            if "name" not in values:
                raise ValueError("name is missing")
            for name in values:
                if name not in ("name", "source", "reference", "note", "risk"):
                    if separator != ",":
                        values[name] = values[name].replace(",", ".")
                    try:
                        values[name] = float(values[name])
                    except ValueError:
                        raise ValueError(f"{name} is {values[name]!r}, not a number") from None
            for point, curve in (("melts", "melting_curve"), ("freezes", "freezing_curve")):
                ends = [values.pop(f"{point}_{end}", None) for end in ("start", "end")]
                if None not in ends:
                    values[curve] = glide(*sorted(ends))
                elif ends != [None, None]:
                    raise ValueError(f"give both {point}_start and {point}_end")
            pcms.append(PCM(**values))
        except ValueError as error:
            raise ValueError(f"row {number}: {error}") from None
    return pcms


def template(path):
    """Write an empty CSV with the right column names, ready to fill in."""
    header = [f"{name} ({unit})" if unit else name for name, unit in UNITS.items()]
    with open(path, "w", newline="", encoding="utf-8") as file:
        csv.writer(file).writerow(header)


def search(text):
    """All materials whose name contains the text."""
    return [pcm for pcm in MATERIALS if text.lower() in pcm.name.lower()]


def find(name):
    """One material by name. Part of the name is enough if it is unique."""
    wanted = name.lower()
    matches = search(name)
    exact = [pcm for pcm in matches if pcm.name.lower() == wanted]
    whole_word = [pcm for pcm in matches if wanted in pcm.name.lower().split()]
    for group in (exact, whole_word, matches):
        if len(group) == 1:
            return group[0]
    if matches:
        names = ", ".join(pcm.name for pcm in matches)
        raise LookupError(f"{name!r} matches several materials: {names}")
    raise LookupError(f"No material called {name!r}")


SOURCES = {
    "slPCMlib": (
        "Barz, Bres & Emhofer (2022), slPCMlib: A Modelica Library for the Prediction of "
        "Effective Thermal Material Properties of Solid/Liquid Phase Change Materials, "
        "Proc. Asian Modelica Conference 2022, Linkoping Electronic Conference Proceedings "
        "193, doi:10.3384/ecp19363. Data: https://github.com/AIT-TES/slPCMlib commit "
        "1762578, taken there from the manufacturer datasheet named for each PCM"
    ),
    "Hohlein2017": (
        "Hohlein, Konig-Haagen & Bruggemann (2017), Thermophysical Characterization of "
        "MgCl2.6H2O, Xylitol and Erythritol as Phase Change Materials, Materials 10(4), "
        "444, doi:10.3390/ma10040444"
    ),
    "Wang2021": (
        "Wang, Xu, Kong, Englmair, Fan, Wei & Furbo (2021), Review on sodium acetate "
        "trihydrate in flexible thermal energy storages, Journal of Energy Storage 40, "
        "102780, doi:10.1016/j.est.2021.102780"
    ),
    "Kim2014": (
        "Kim, Yu & Chea (2014), Fundamental study on development of latent heat storage "
        "material for waste heat recovery of biomass gasification, Journal of the Korean "
        "Society of Marine Engineering 38(5), 533-540, doi:10.5916/jkosme.2014.38.5.533"
    ),
    "Tombrink2022": (
        "Tombrink & Bauer (2022), Demand-based process steam from renewable energy, "
        "Applied Energy 321, 119325, doi:10.1016/j.apenergy.2022.119325"
    ),
    "Martinez2024": (
        "Martinez, Borri, Mani Kala, Ushak & Cabeza (2025), Phase change materials for "
        "thermal energy storage in industrial applications, Heliyon 11(1), e41025, "
        "doi:10.1016/j.heliyon.2024.e41025"
    ),
    "Oro2012": (
        "Oro, de Gracia, Castell, Farid & Cabeza (2012), Review on phase change materials "
        "(PCM) for cold thermal energy storage applications, Applied Energy, "
        "doi:10.1016/j.apenergy.2012.03.058"
    ),
    "PureTemp": "PureTemp 18 technical data sheet, https://puretemp.com",
    "OSTI2573275": (
        "Tamraparni, Rendall, Shen, Hun et al. (2025), Experimental investigation on phase "
        "change material-based finned tube heat exchanger for thermal energy storage and "
        "building envelope thermal management, Applied Thermal Engineering, "
        "doi:10.1016/j.applthermaleng.2025.126490"
    ),
    "ToolBox-ice": (
        "Engineering ToolBox, Ice - Thermal Properties, "
        "https://www.engineeringtoolbox.com/ice-thermal-properties-d_576.html"
    ),
    "ToolBox-water": (
        "Engineering ToolBox, Water - Thermophysical Properties, "
        "https://www.engineeringtoolbox.com/water-thermal-properties-d_162.html"
    ),
    "FAO": (
        "FAO, Some useful facts about water and ice, "
        "https://www.fao.org/4/T0713E/T0713E0c.htm"
    ),
}

# The slPCMlib values are reused under the BSD licence in LICENSE-slPCMlib.txt.
# Its melting and freezing temperatures are where half the material has changed
# phase, worked out from the curves in slPCMlib.
#
# name, melts, freezes, latent heat, cp solid, cp liquid, k solid, k liquid,
# density solid, density liquid, source, reference, note, risk, highest temperature
#
# Where a source gives several latent heats, a measured value is used if there is
# one, and otherwise the lowest.

MATERIALS = [
    PCM("Axiotherm ATS -63", -62.1, None, 140, 3, 3, 0.6, 0.6, 1436, 1350,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_minus_63.mo",
        "no freezing data in source", "medium"),
    PCM("Rubitherm SP-50", -51.3, -53.6, 188, 2, 2, 0.6, 0.6, 1100, 1300,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-06-03; Media_Rubitherm_SP/Rubitherm_SP_minus_50.mo",
        "", "medium"),
    PCM("Axiotherm ATS -50", -50.0, None, 177, 3, 3, 0.6, 0.6, 1378, 1240,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_minus_50.mo",
        "no freezing data in source", "medium"),
    PCM("Axiotherm ATS -40", -37.7, -39.6, 137, 3, 3, 0.6, 0.6, 1543, 1450,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_minus_40.mo",
        "", "medium"),
    PCM("Axiotherm ATS -34", -33.8, -38.3, 200, 3, 3, 0.6, 0.6, 1255, 1180,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_minus_34.mo",
        "", "medium"),
    PCM("Aluminium nitrate brine (30.5 wt)", -30.6, None, 131, None, None, None, None, 1251, 1283,
        "Oro2012", "Table 1",
        "", "medium"),
    PCM("PLUSS savE HS30N", -29.9, -31.3, 173, 2.1, 2.7, 5, 0.7, 1460, 1425,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS30N.mo",
        "CHECK: solid k high for ice/brine", "medium"),
    PCM("Rubitherm SP-30", -28.9, -31.1, 230, 2, 2, 0.6, 0.6, 1100, 1200,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-06-03; Media_Rubitherm_SP/Rubitherm_SP_minus_30.mo",
        "", "medium"),
    PCM("Rubitherm SP-28", -28.5, -29.5, 246, 2, 2, 0.6, 0.6, 1300, 1200,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP_minus_28.mo",
        "", "medium"),
    PCM("PLUSS savE HS26N", -24.8, -26.2, 244, 1.7, 3.6, 5, 0.7, 1122, 1200,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS26N.mo",
        "CHECK: solid k high for ice/brine", "medium"),
    PCM("Axiotherm ATS -24", -23.5, -25.1, 300, 3, 3, 0.6, 0.6, 1191, 1120,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_minus_24.mo",
        "", "medium"),
    PCM("Rubitherm SP-24", -22.6, -24.2, 219, 2, 2, 0.6, 0.6, 1200, 1300,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP_minus_24.mo",
        "", "medium"),
    PCM("Climator ClimSel C-21", -21.2, -22.8, 217, 3.1, 4.2, 1.45, 0.33, 1300, 1300,
        "slPCMlib", "Climator Sweden AB datasheet, accessed 2022-10-14; Media_Climator/ClimSel_C_m_21.mo",
        "", "medium"),
    PCM("Sodium chloride brine (22.4 wt)", -21.2, None, 222, None, None, None, None, 1108, 1165,
        "Oro2012", "Table 1",
        "corrosive", "medium"),
    PCM("Rubitherm SP-21", -20.9, -22.1, 278, 2, 2, 0.6, 0.6, 1300, 1200,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP_minus_21.mo",
        "", "medium"),
    PCM("PLUSS savE HS23N", -20.8, -23.1, 248, 1.58, 3.4, 4.98, 0.702, 1078, 1155,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS23N.mo",
        "CHECK: solid k high for ice/brine", "medium"),
    PCM("Axiotherm ATS -21", -20.6, -22.9, 274, 3, 3, 0.6, 0.6, 1234, 1160,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_minus_21.mo",
        "", "medium"),
    PCM("PLUSS savE HS18N", -17.5, -20.0, 223, 3.9, 3.48, 5, 0.44, 1083, 1095,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS18N.mo",
        "CHECK: solid k high for ice/brine", "medium"),
    PCM("Climator ClimSel C-18", -17.4, -19.5, 237, 2.85, 3.4, 2.17, 0.56, 1400, 1400,
        "slPCMlib", "Climator Sweden AB datasheet, accessed 2022-10-14; Media_Climator/ClimSel_C_m_18.mo",
        "", "medium"),
    PCM("Rubitherm SP-17", -16.4, -18.6, 301, 2, 2, 0.6, 0.6, 1200, 1100,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP_minus_17.mo",
        "", "medium"),
    PCM("PLUSS savE HS15N", -14.8, -17.2, 302, 1.87, 3.4, 5.26, 0.53, 1016, 1070,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS15N.mo",
        "CHECK: solid k high for ice/brine", "medium"),
    PCM("Axiotherm ATS -12", -11.9, -12.3, 312, 3, 3, 0.6, 0.6, 1064, 1000,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_minus_12.mo",
        "", "medium"),
    PCM("Rubitherm SP-11", -11.1, -11.4, 266, 2, 2, 0.6, 0.6, 1100, 1200,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP_minus_11.mo",
        "", "medium"),
    PCM("PLUSS savE HS10N", -10.8, -12.0, 302, 1.9, 3.4, 4.25, 0.6, 1057, 1125,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS10N.mo",
        "CHECK: solid k high for ice/brine", "medium"),
    PCM("Axiotherm ATS -10", -10.0, -11.1, 302, 3, 3, 0.6, 0.6, 1289, 1160,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_minus_10.mo",
        "", "medium"),
    PCM("Rubitherm RT-9HC", -9.6, -9.9, 221, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-09-29; Media_Rubitherm_RT/Rubitherm_RT_minus_9HC.mo",
        "", "low"),
    PCM("Axiotherm ATS -6", -5.9, -7.1, 308, 3, 3, 0.6, 0.6, 1170, 1100,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_minus_6.mo",
        "", "medium"),
    PCM("PLUSS savE HS7N", -5.9, -7.0, 267, 2, 3.5, 1.76, 0.55, 1026, 1120,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS7N.mo",
        "", "medium"),
    PCM("Rubitherm SP-7", -5.9, -6.7, 224, 2, 2, 0.6, 0.6, 1250, 1150,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP_minus_7.mo",
        "", "medium"),
    PCM("Rubitherm RT-4", -4.5, -5.5, 151, 2, 2, 0.2, 0.2, 880, 760,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-09-29; Media_Rubitherm_RT/Rubitherm_RT_minus_4.mo",
        "", "low"),
    PCM("Axiotherm ATS -3", -2.9, -4.1, 278, 3, 3, 0.6, 0.6, 1170, 1100,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_minus_3.mo",
        "", "medium"),
    PCM("PLUSS savE HS3N", -2.0, -3.0, 330, 1.8, 3.98, 2.2, 0.35, 985, 1060,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS3N.mo",
        "", "medium"),
    PCM("Water/ice", 0, None, 334, 2.05, 4.187, 2.22, 0.58, 916.2, 999.8,
        "ToolBox-ice, ToolBox-water, FAO", "ice values at 0 C; liquid k (FAO) at 10 C",
        "expands on freezing", "low"),
    PCM("PLUSS savE HS01", 0.2, -0.2, 332, 2, 3.9, 2.2, 0.55, 924, 1010,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS01.mo",
        "", "medium"),
    PCM("Rubitherm RT0", 0.3, -1.0, 184, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-09-30; Media_Rubitherm_RT/Rubitherm_RT0.mo",
        "", "low"),
    PCM("Rubitherm RT2HC", 1.6, 1.5, 171, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-09-30; Media_Rubitherm_RT/Rubitherm_RT2HC.mo",
        "", "low"),
    PCM("Rubitherm RT3HC", 2.1, 1.9, 165, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-09-30; Media_Rubitherm_RT/Rubitherm_RT3HC.mo",
        "", "low"),
    PCM("Rubitherm RT4", 3.4, 3.2, 143, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-09-30; Media_Rubitherm_RT/Rubitherm_RT4.mo",
        "", "low"),
    PCM("Rubitherm RT5", 4.2, None, 147, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-09-30; Media_Rubitherm_RT/Rubitherm_RT5.mo",
        "no freezing data in source", "low"),
    PCM("Crodatherm 5", 4.4, 3.9, 204, 1.8, 1.7, 0.23, 0.15, 924, 870,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_5.mo",
        "", "low"),
    PCM("Axiotherm ATP 4", 4.8, 3.9, 225, 2, 2, 0.2, 0.2, 833, 750,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_4.mo",
        "", "low"),
    PCM("Rubitherm SP5_gel", 5.3, 3.8, 145, 2, 2, 0.6, 0.6, 1400, 1300,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP5_gel.mo",
        "", "medium"),
    PCM("Rubitherm RT5HC", 5.6, 5.0, 241, 2, 2, 0.2, 0.2, 880, 760,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-03-21; Media_Rubitherm_RT/Rubitherm_RT5HC.mo",
        "", "low"),
    PCM("Axiotherm ATP 6", 5.8, 5.7, 236, 2, 2, 0.2, 0.2, 822, 740,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_6.mo",
        "", "low"),
    PCM("Crodatherm 6.5", 6.9, 5.0, 191, 1.4, 1.9, 0.24, 0.15, 921, 957,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_6_dot_5.mo",
        "CHECK: liquid denser than solid", "low"),
    PCM("Rubitherm RT8", 7.1, 6.0, 154, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-12-02; Media_Rubitherm_RT/Rubitherm_RT8.mo",
        "", "low"),
    PCM("Rubitherm SP7_gel", 7.6, 6.1, 137, 2, 2, 0.6, 0.6, 1400, 1300,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP7_gel.mo",
        "", "medium"),
    PCM("Rubitherm RT8HC", 7.8, 7.0, 160, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2023-01-02; Media_Rubitherm_RT/Rubitherm_RT8HC.mo",
        "", "low"),
    PCM("Climator ClimSel C7", 7.9, 2.8, 55, 3.3, 3.8, 0.78, 0.59, 1400, 1400,
        "slPCMlib", "Climator Sweden AB datasheet, accessed 2022-10-14; Media_Climator/ClimSel_C7.mo",
        "freezes 5 K below melting", "medium"),
    PCM("Lithium chlorate trihydrate", 8, None, 155, None, None, None, None, 1720, 1530,
        "Oro2012", "Table 1",
        "oxidiser; other sources give 253 kJ/kg", "high"),
    PCM("Rubitherm RT10", 8.2, None, 142, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-04-10; Media_Rubitherm_RT/Rubitherm_RT10.mo",
        "no freezing data in source", "low"),
    PCM("Crodatherm 9.5", 8.9, 8.8, 192, 2.2, 2.1, 0.24, 0.15, 963, 858,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_9_dot_5.mo",
        "", "low"),
    PCM("Rubitherm RT12", 9.2, 8.3, 142, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-08-30; Media_Rubitherm_RT/Rubitherm_RT12.mo",
        "", "low"),
    PCM("Rubitherm RT10HC", 9.3, 8.9, 176, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-06-10; Media_Rubitherm_RT/Rubitherm_RT10HC.mo",
        "", "low"),
    PCM("Rubitherm SP9_gel", 10.6, 8.8, 136, 2, 2, 0.6, 0.6, 1400, 1300,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP9_gel.mo",
        "", "medium"),
    PCM("Climator ClimSel C10", 11.0, 6.1, 78, 2.5, 3, 0.83, 0.7, 1400, 1400,
        "slPCMlib", "Climator Sweden AB datasheet, accessed 2022-10-14; Media_Climator/ClimSel_C10.mo",
        "", "medium"),
    PCM("Rubitherm RT11HC", 11.4, 11.2, 191, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-08-10; Media_Rubitherm_RT/Rubitherm_RT11HC.mo",
        "", "low"),
    PCM("Rubitherm SP11_gel", 11.6, 9.8, 143, 2, 2, 0.6, 0.6, 1330, 1320,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP11_gel.mo",
        "", "medium"),
    PCM("Axiotherm ATP 12", 13.2, 11.6, 189, 2, 2, 0.2, 0.2, 889, 800,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_12.mo",
        "", "low"),
    PCM("Crodatherm 15", 13.2, 11.5, 176, 2, 1.9, 0.29, 0.1, 896, 859,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_15.mo",
        "", "low"),
    PCM("Rubitherm RT15", 13.2, None, 145, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT15.mo",
        "no freezing data in source", "low"),
    PCM("Axiotherm ATP 16", 15.6, 15.2, 143, 2, 2, 0.2, 0.2, 856, 770,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_16.mo",
        "", "low"),
    PCM("Caprylic acid", 16, None, 148.5, None, None, None, 0.149, 981, 901,
        "Oro2012", "Table 1",
        "", "medium"),
    PCM("Rubitherm SP15_gel", 16.2, 15.0, 143, 2, 2, 0.6, 0.6, 1400, 1300,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP15_gel.mo",
        "", "medium"),
    PCM("Rubitherm RT18HC", 17.8, 17.3, 233, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT18HC.mo",
        "", "low"),
    PCM("Axiotherm ATP 18", 17.9, 17.9, 237, 2, 2, 0.2, 0.2, 844, 760,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_18.mo",
        "", "low"),
    PCM("PureTemp 18", 18, None, 192, None, 1.74, 0.25, 0.15, 950, 860,
        "PureTemp", "PureTemp 18 technical data sheet",
        "", "low"),
    PCM("Crodatherm 19", 18.3, 17.9, 174, 2.5, 1.8, 0.23, 0.16, 911, 850,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_19.mo",
        "", "low"),
    PCM("Axiotherm ATP 20", 20.2, 19.9, 187, 2.5, 2.5, 0.2, 0.2, 894, 840,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_20.mo",
        "", "low"),
    PCM("Crodatherm 21", 20.3, 19.8, 187, 2.3, 1.9, 0.18, 0.15, 891, 850,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_21.mo",
        "", "low"),
    PCM("Rubitherm RT21HC", 20.9, 20.1, 166, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT21HC.mo",
        "", "low"),
    PCM("Rubitherm RT21", 21.1, 18.8, 141, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-10-31; Media_Rubitherm_RT/Rubitherm_RT21.mo",
        "", "low"),
    PCM("Rubitherm RT22HC", 21.4, None, 154, 2, 2, 0.2, 0.2, 760, 700,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT22HC.mo",
        "no freezing data in source", "low"),
    PCM("Rubitherm SP21EK", 21.4, 20.4, 151, 2, 2, 0.5, 0.5, 1600, 1500,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP21EK.mo",
        "", "medium"),
    PCM("Crodatherm 24W", 22.0, 21.9, 160, 3.7, 2.2, 0.22, 0.16, 906, 843,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_24W.mo",
        "", "low"),
    PCM("PureTemp 23", 23, None, 201, 1.84, 1.99, 0.25, 0.15, 910, 830,
        "OSTI2573275", "Table 2",
        "", "low"),
    PCM("Climator ClimSel C21", 23.1, 20.9, 84, 4.4, 3.4, 0.93, 0.75, 1500, 1500,
        "slPCMlib", "Climator Sweden AB datasheet, accessed 2022-10-14; Media_Climator/ClimSel_C21.mo",
        "", "medium"),
    PCM("PLUSS savE HS22", 23.1, 21.1, 165, 2.27, 2.53, 1.13, 0.56, 1651, 1540,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS22.mo",
        "", "medium"),
    PCM("Axiotherm ATP 23", 23.3, 20.7, 197, 2, 2, 0.2, 0.2, 889, 800,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_23.mo",
        "", "low"),
    PCM("Rubitherm SP24E", 23.9, 22.8, 183, 2, 2, 0.5, 0.5, 1600, 1500,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP24E.mo",
        "", "medium"),
    PCM("Rubitherm RT24HC", 24.3, 23.5, 178, 2, 2, 0.2, 0.2, 800, 700,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-11-18; Media_Rubitherm_RT/Rubitherm_RT24HC.mo",
        "", "low"),
    PCM("Rubitherm RT25HC", 24.3, 23.6, 199, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT25HC.mo",
        "", "low"),
    PCM("Rubitherm SP25E2", 24.8, 23.1, 143, 2, 2, 0.5, 0.5, 1600, 1500,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP25E2.mo",
        "", "medium"),
    PCM("Rubitherm SP26E", 25.8, 24.6, 175, 2, 2, 0.5, 0.5, 1600, 1500,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP26E.mo",
        "", "medium"),
    PCM("Climator ClimSel C24", 26.0, 23.4, 81, 4, 3, 0.74, 0.93, 1400, 1400,
        "slPCMlib", "Climator Sweden AB datasheet, accessed 2022-10-14; Media_Climator/ClimSel_C24.mo",
        "", "medium"),
    PCM("PLUSS savE HS24", 27.4, 26.3, 192, 2.07, 2.42, 1.05, 0.55, 1621, 1510,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS24.mo",
        "", "medium"),
    PCM("Rubitherm RT28HC", 27.6, None, 220, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT28HC.mo",
        "no freezing data in source", "low"),
    PCM("Rubitherm SP29Eu", 27.7, 25.9, 170, 2, 2, 0.5, 0.5, 1600, 1500,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP29Eu.mo",
        "", "medium"),
    PCM("Axiotherm ATP 28", 27.8, 27.8, 229, 2, 2, 0.2, 0.2, 844, 760,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_28.mo",
        "", "low"),
    PCM("Crodatherm 29", 28.4, 27.0, 196, 2.3, 1.4, 0.22, 0.15, 917, 851,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_29.mo",
        "", "low"),
    PCM("PLUSS savE HS29", 28.4, 28.0, 193, 1.51, 2.62, 0.478, 0.382, 1681, 1530,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS29.mo",
        "", "medium"),
    PCM("Climator ClimSel C28", 29.5, 26.7, 144, 3.3, 2.4, 0.98, 0.72, 1500, 1500,
        "slPCMlib", "Climator Sweden AB datasheet, accessed 2022-10-14; Media_Climator/ClimSel_C28.mo",
        "", "medium"),
    PCM("Crodatherm 32", 30.2, 29.9, 176, 2.3, 1.4, 0.22, 0.16, 916, 836,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_32.mo",
        "", "low"),
    PCM("Rubitherm RT31", 31.1, 30.7, 149, 2, 2, 0.2, 0.2, 880, 760,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-10-31; Media_Rubitherm_RT/Rubitherm_RT31.mo",
        "", "low"),
    PCM("Climator ClimSel C32", 31.5, 28.2, 89, 4.9, 3.5, 0.76, 1.08, 1500, 1500,
        "slPCMlib", "Climator Sweden AB datasheet, accessed 2022-10-14; Media_Climator/ClimSel_C32.mo",
        "", "medium"),
    PCM("Axiotherm ATS 30", 31.7, 28.8, 172, 2, 2, 0.6, 0.6, 1383, 1300,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_30.mo",
        "", "medium"),
    PCM("Rubitherm SP31", 32.1, 29.8, 195, 2, 2, 0.5, 0.5, 1350, 1300,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP31.mo",
        "", "medium"),
    PCM("Rubitherm RT35", 34.7, None, 129, 2, 2, 0.2, 0.2, 860, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-09-02; Media_Rubitherm_RT/Rubitherm_RT35.mo",
        "no freezing data in source", "low"),
    PCM("Rubitherm RT35HC", 35.2, 34.5, 215, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT35HC.mo",
        "", "low"),
    PCM("PLUSS savE HS36", 35.9, 34.5, 142, 1.98, 2.32, 0.5, 0.47, 1967, 1850,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS36.mo",
        "", "medium"),
    PCM("Axiotherm ATP 36", 36.0, 35.8, 203, 2, 2, 0.2, 0.2, 889, 800,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_36.mo",
        "", "low"),
    PCM("Crodatherm 37", 36.0, 35.9, 190, 2.3, 1.4, 0.24, 0.17, 957, 819,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_37.mo",
        "", "low"),
    PCM("Rubitherm RT38", 36.4, 36.0, 154, 2, 2, 0.2, 0.2, 880, 750,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-11-30; Media_Rubitherm_RT/Rubitherm_RT38.mo",
        "", "low"),
    PCM("Rubitherm RT42", 40.7, 40.6, 140, 2, 2, 0.2, 0.2, 880, 760,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT42.mo",
        "", "low"),
    PCM("Axiotherm ATP 43", 42.6, 42.7, 231, 2, 2, 0.2, 0.2, 844, 760,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_43.mo",
        "", "low"),
    PCM("Rubitherm RT44HC", 42.8, 41.7, 221, 2, 2, 0.2, 0.2, 800, 700,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT44HC.mo",
        "", "low"),
    PCM("Rubitherm RT47", 44.8, 44.0, 133, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT47.mo",
        "", "low"),
    PCM("Crodatherm 47", 45.8, 45.8, 181, 1.9, 2, 0.25, 0.16, 940, 829,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_47.mo",
        "", "low"),
    PCM("Axiotherm ATS 44", 46.4, 43.8, 194, 3, 3, 0.6, 0.6, 1489, 1400,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_44.mo",
        "", "medium"),
    PCM("Rubitherm RT50", 48.3, None, 138, 2, 2, 0.2, 0.2, 880, 760,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT50.mo",
        "no freezing data in source", "low"),
    PCM("Axiotherm ATS 50", 49.6, 46.8, 191, 3, 3, 0.6, 0.6, 1383, 1300,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_50.mo",
        "", "medium"),
    PCM("Climator ClimSel C48", 49.6, 46.9, 94, 5, 3.5, 0.76, 0.53, 1300, 1300,
        "slPCMlib", "Climator Sweden AB datasheet, accessed 2022-10-14; Media_Climator/ClimSel_C48.mo",
        "", "medium"),
    PCM("Rubitherm SP50", 50.3, 47.6, 206, 2, 2, 0.6, 0.6, 1400, 1300,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP50.mo",
        "", "medium"),
    PCM("Axiotherm ATP 52", 51.7, 50.8, 200, 2, 2, 0.2, 0.2, 889, 800,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_52.mo",
        "", "low"),
    PCM("Crodatherm 53", 52.3, 51.4, 185, 1.9, 2.2, 0.28, 0.16, 904, 829,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_53.mo",
        "", "low"),
    PCM("Rubitherm RT54HC", 53.9, 53.8, 170, 2, 2, 0.2, 0.2, 850, 800,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT54HC.mo",
        "", "low"),
    PCM("Rubitherm RT55", 53.9, 53.8, 129, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT55.mo",
        "", "low"),
    PCM("Rubitherm RT60", 56.3, None, 154, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT60.mo",
        "no freezing data in source", "low"),
    PCM("Axiotherm ATS 58", 57.2, 56.4, 196, 3, 3, 0.6, 0.6, 1362, 1280,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_58.mo",
        "", "medium"),
    PCM("Rubitherm SP58", 57.4, 55.0, 218, 2, 2, 0.6, 0.6, 1300, 1200,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP58.mo",
        "", "medium"),
    PCM("Climator ClimSel C58", 57.7, 54.7, 210, 3.2, 2.25, 0.57, 0.47, 1400, 1400,
        "slPCMlib", "Climator Sweden AB datasheet, accessed 2022-10-14; Media_Climator/ClimSel_C58.mo",
        "", "medium"),
    PCM("Sodium acetate trihydrate (pure)", 58, None, 264, 2.09, 3.1, 0.6, 0.385, 1450, 1280,
        "Wang2021", "Table 1; cp_s from Table 2 at 325 K (Table 1 says 2.9); solid/liquid order inferred",
        "supercools strongly: needs a trigger or additives", "medium"),
    PCM("PLUSS savE HS58", 58.3, 54.8, 243, 2.4, 3.15, 0.61, 0.51, 1400, 1320,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS58.mo",
        "", "medium"),
    PCM("Axiotherm ATP 60", 59.1, 58.9, 201, 2, 2, 0.2, 0.2, 889, 800,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_60.mo",
        "", "low"),
    PCM("Crodatherm 60", 59.5, 59.5, 181, 2.3, 1.4, 0.29, 0.27, 922, 821,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_60.mo",
        "", "low"),
    PCM("PureTemp 60", 60, None, 220, 2, 2.4, 0.25, 0.15, 960, 870,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("Rubitherm RT65", 61.1, None, 124, 2, 2, 0.2, 0.2, 880, 780,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT65.mo",
        "no freezing data in source", "low"),
    PCM("Rubitherm RT62HC", 62.8, None, 210, 2, 2, 0.2, 0.2, 850, 840,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT62HC.mo",
        "no freezing data in source", "low"),
    PCM("PureTemp 63", 63, None, 206, 1.9, 2.2, 0.25, 0.15, 920, 840,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("Rubitherm RT64HC", 63.2, 62.6, 237, 2, 2, 0.2, 0.2, 880, 780,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT64HC.mo",
        "", "low"),
    PCM("PureTemp 68", 68, None, 213, 1.9, 1.9, 0.25, 0.15, 960, 870,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("Rubitherm RT69HC", 69.0, 68.8, 191, 2, 2, 0.2, 0.2, 940, 840,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT69HC.mo",
        "", "low"),
    PCM("Rubitherm RT70HC", 70.1, 69.7, 216, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT70HC.mo",
        "", "low"),
    PCM("Axiotherm ATP 70", 70.5, 69.8, 209, 2, 2, 0.2, 0.2, 889, 800,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_70.mo",
        "", "low"),
    PCM("Rubitherm SP70", 71.2, 67.9, 121, 2, 2, 0.6, 0.6, 1500, 1300,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-11-24; Media_Rubitherm_SP/Rubitherm_SP70.mo",
        "", "medium"),
    PCM("Salt hydrate H 72", 72, None, 162, 2.3, 2.9, 0.32, 0.3, 1504, 1494,
        "Martinez2024", "Table 1",
        "", "medium"),
    PCM("Climator ClimSel C70", 74.6, 69.7, 100, 2.35, 2.8, 0.81, 0.81, 1700, 1700,
        "slPCMlib", "Climator Sweden AB datasheet, accessed 2022-10-14; Media_Climator/ClimSel_C70.mo",
        "", "medium"),
    PCM("Rubitherm RT82", 77.4, None, 144, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT82.mo",
        "no freezing data in source", "low"),
    PCM("Axiotherm ATP 78", 77.7, 77.6, 199, 2, 2, 0.2, 0.2, 889, 800,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_78.mo",
        "", "low"),
    PCM("Barium hydroxide octahydrate", 78, None, 266, 1.2, 2.4, 1.23, 0.65, 2180, 1937,
        "Martinez2024", "Table 1",
        "toxic", "high"),
    PCM("Rubitherm RT80HC", 78.3, 77.9, 203, 2, 2, 0.2, 0.2, 900, 800,
        "slPCMlib", "Rubitherm datasheet, accessed 2021-05-19; Media_Rubitherm_RT/Rubitherm_RT80HC.mo",
        "", "low"),
    PCM("PLUSS savE HS78", 78.4, 77.2, 248, 1.46, 1.59, 0.7, 0.89, 1890, 1900,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS78.mo",
        "", "medium"),
    PCM("Axiotherm ATS 84", 83.3, 82.4, 109, 2, 2, 0.6, 0.6, 1755, 1650,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_84.mo",
        "", "medium"),
    PCM("Rubitherm SP90", 89.2, 87.8, 127, 2, 2, 0.6, 0.6, 1700, 1650,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-11-24; Media_Rubitherm_SP/Rubitherm_SP90.mo",
        "", "medium"),
    PCM("PLUSS savE HS89", 89.6, 86.8, 160, 3.8, 2.65, 0.7, 0.89, 1630, 1540,
        "slPCMlib", "PLUSS datasheet, accessed 2022-02-13; Media_PLUSS_HS/PLUSS_savE_HS89.mo",
        "", "medium"),
    PCM("Axiotherm ATS 89", 89.7, 88.7, 114, 2, 2, 0.6, 0.6, 1681, 1580,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_89.mo",
        "", "medium"),
    PCM("Rubitherm RT90HC", 91.0, 90.1, 127, 2, 2, 0.2, 0.2, 950, 850,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-12-06; Media_Rubitherm_RT/Rubitherm_RT90HC.mo",
        "", "low"),
    PCM("Rubitherm RT100HC", 100.8, 99.0, 133, 2, 2, 0.2, 0.2, 1000, 850,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT100HC.mo",
        "", "low"),
    PCM("Rubitherm RT100", 100.9, None, 184, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT100.mo",
        "no freezing data in source", "low"),
    PCM("Rubitherm RT111HC", 111.1, 110.6, 190, 2, 2, 0.2, 0.2, 900, 800,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-12-06; Media_Rubitherm_RT/Rubitherm_RT111HC.mo",
        "", "low"),
    PCM("Magnesium chloride hexahydrate", 115.1, 112.3, 167, 1.83, 2.57, 0.7, 0.63, 1595.5, 1455.7,
        "Hohlein2017", "authors' measurements; Tf from 2.8 K supercooling of a 100 g sample",
        "up to 30 K supercooling in small samples", "medium"),
    PCM("Axiotherm ATS 115", 116.1, 115.0, 130, 2, 2, 0.6, 0.6, 1596, 1500,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_115.mo",
        "", "medium"),
    PCM("Erythritol", 118.1, 71.2, 353, 1.34, 2.87, 0.89, 0.33, 1440.4, 1289.1,
        "Hohlein2017", "authors' measurements; Tf from the larger-sample test",
        "freezes 47 K below melting unless seeded", "medium"),
    PCM("PureTemp 151", 151, None, 217, 2.1, 2.2, 0.25, 0.15, 1490, 1360,
        "Martinez2024", "Table 2",
        "", "low"),
    PCM("D-Mannitol", 168.9, None, 303, 1.62, 2.85, 0.5, 0.42, 1400, 1390,
        "Kim2014", "Table 1",
        "no freezing data in source; check supercooling", "medium"),
    PCM("KNO3-NaNO3 eutectic", 222, None, 108, 1.355, 1.492, 0.3835, 0.4574, 2055, 1965,
        "Tombrink2022", "Table 4 (cites Bauer 2010; Schinke 1960)",
        "technical grade measured lower: 94 kJ/kg", "medium"),
    PCM("Sodium nitrate", 306, None, 178, 1.384, 1.655, 0.73, 0.514, 2113, 1908,
        "Tombrink2022", "Table 3 (cites Bauer 2012; Nagasaka 1991; Schinke 1960)",
        "", "medium"),
]


def _with_curves(pcm):
    if pcm.name in CURVES:
        melting, freezing = CURVES[pcm.name]
        return pcm._copy(melting_curve=melting, freezing_curve=freezing)
    return pcm


MATERIALS = [_with_curves(pcm) for pcm in MATERIALS]
