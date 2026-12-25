"""Material data. Each PCM names the source its values came from."""

import csv
from dataclasses import dataclass, field, replace
from typing import Callable, Optional, Union

from .curves import CURVES, RANGES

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
PAIRS = (("cp_solid", "cp_liquid"), ("k_solid", "k_liquid"), ("rho_solid", "rho_liquid"))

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

    You need a name, melting point, latent heat and at least one density. The rest
    is optional. Anything filled in for you is listed in `assumed`.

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
        if self.rho_solid is None and self.rho_liquid is None:
            raise ValueError(f"{self.name}: give rho_solid, rho_liquid or both")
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
        """C that the melting point moves per MPa, or None if it can't be worked out.

        From the Clausius-Clapeyron equation, dT/dp = T x (change in volume) / latent
        heat. It is an estimate, as densities are rarely measured at the melting point.
        """
        if self.melting_slope is not None:
            return self.melting_slope
        if "rho_solid" in self._filled or "rho_liquid" in self._filled:
            return None
        expansion = 1 / at(self.rho_liquid, self.melts) - 1 / at(self.rho_solid, self.melts)
        return (self.melts + 273.15) * expansion / (self.latent_heat * 1000) * 1e6

    def at_pressure(self, pressure):
        """This material at another absolute pressure in kPa."""
        if abs(pressure - ATMOSPHERE) < 1e-9:
            return self
        slope = self.pressure_slope()
        if slope is None:
            remark = "pressure has no effect, as only one density is known"
            moved = self._copy()
        else:
            shift = slope * (pressure - ATMOSPHERE) / 1000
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
    "Li2021": (
        "Li, Lu, Huang, Chang, Yu, Jiang, Yu & Roskilly (2021), Applications and "
        "technological challenges for heat recovery, storage and utilisation with latent "
        "thermal energy storage, Applied Energy 283, 116277, "
        "doi:10.1016/j.apenergy.2020.116277"
    ),
    "Vakhshouri2019": (
        "Vakhshouri (2020), Paraffin as Phase Change Material, in Paraffin - an Overview, "
        "IntechOpen, doi:10.5772/intechopen.90487"
    ),
    "Oro2012": (
        "Oro, de Gracia, Castell, Farid & Cabeza (2012), Review on phase change materials "
        "(PCM) for cold thermal energy storage applications, Applied Energy, "
        "doi:10.1016/j.apenergy.2012.03.058"
    ),
    "Comaschi": (
        "Comaschi (2025-26), Phase Change Materials for Sustainable Thermal Energy Storage, "
        "master's thesis, Politecnico di Milano, https://www.politesi.polimi.it"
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

# Rows left out of the sources above, and why.
REJECTED = {
    "LiNO3-KCl (58.1:48.9)": "composition does not add up to 100%",
    "KCl-ZnCl2 (1:46)": "composition does not add up to 100%",
    "MgCl2-NaCl (1:52)": "composition does not add up to 100%",
    "Li2CO3-K2CO3 (1:53)": "composition does not add up to 100%",
    "NaCl-CaCl2 (1:67)": "composition does not add up to 100%",
    "NaF-KF-K2CO3 (1:21:62)": "composition does not add up to 100%",
    "RT100 (Li2021)": "density of 1630 is not possible for a paraffin",
    "Salicylic acid": "decomposed while melting in tests",
    "Diethylene glycol": "same values as triethylene glycol in the source",
    "Tetrahydrofuran": "mixture not stated",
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
    PCM("Triethylene glycol", -7, None, 247, None, None, None, None, None, 1200,
        "Oro2012", "Table 1",
        "", "medium"),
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
    PCM("Water + polyacrylamide", 0, None, 295, None, None, None, 0.486, None, 1047,
        "Oro2012", "Table 1",
        "", "low"),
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
    PCM("n-tetradecane (C14)", 6, None, 228, None, None, None, 0.14, None, 763,
        "Vakhshouri2019", "Table 2",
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
    PCM("PEG 400", 8, None, 99.6, None, None, None, 0.187, None, 1125,
        "Oro2012", "Table 1",
        "", "low"),
    PCM("Lithium chlorate trihydrate", 8, None, 155, None, None, None, None, 1720, 1530,
        "Oro2012", "Table 1",
        "oxidiser; other sources give 253 kJ/kg", "high"),
    PCM("Rubitherm RT10", 8.2, None, 142, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-04-10; Media_Rubitherm_RT/Rubitherm_RT10.mo",
        "no freezing data in source", "low"),
    PCM("Formic acid", 8.3, None, 247, None, None, None, None, 1220, None,
        "Vakhshouri2019", "Table 1",
        "corrosive", "high"),
    PCM("Crodatherm 9.5", 8.9, 8.8, 192, 2.2, 2.1, 0.24, 0.15, 963, 858,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_9_dot_5.mo",
        "", "low"),
    PCM("Rubitherm RT12", 9.2, 8.3, 142, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-08-30; Media_Rubitherm_RT/Rubitherm_RT12.mo",
        "", "low"),
    PCM("Rubitherm RT10HC", 9.3, 8.9, 176, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-06-10; Media_Rubitherm_RT/Rubitherm_RT10HC.mo",
        "", "low"),
    PCM("n-pentadecane (C15)", 10, None, 205, None, None, None, 0.2, None, 770,
        "Vakhshouri2019", "Table 2",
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
    PCM("Dimethyl sulfoxide", 16.5, None, 85.7, None, None, None, None, None, 1009,
        "Oro2012", "Table 1",
        "", "medium"),
    PCM("Rubitherm RT18HC", 17.8, 17.3, 233, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT18HC.mo",
        "", "low"),
    PCM("Axiotherm ATP 18", 17.9, 17.9, 237, 2, 2, 0.2, 0.2, 844, 760,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_18.mo",
        "", "low"),
    PCM("n-hexadecane (C16)", 18, None, 237, None, None, None, 0.2, None, 770,
        "Vakhshouri2019", "Table 2",
        "", "low"),
    PCM("PureTemp 18", 18, None, 192, None, 1.74, 0.25, 0.15, 950, 860,
        "PureTemp", "PureTemp 18 technical data sheet",
        "", "low"),
    PCM("Glycerin", 18, None, 199, None, None, None, 0.285, 1250, None,
        "Vakhshouri2019", "Table 1",
        "check supercooling", "medium"),
    PCM("Crodatherm 19", 18.3, 17.9, 174, 2.5, 1.8, 0.23, 0.16, 911, 850,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_19.mo",
        "", "low"),
    PCM("Potassium fluoride tetrahydrate", 18.5, None, 231, None, None, None, None, None, 1447,
        "Oro2012", "Table 1",
        "toxic, corrosive", "high"),
    PCM("Butyl stearate", 19, None, 140, None, None, None, None, None, 760,
        "Oro2012", "Table 1",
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
    PCM("n-heptadecane (C17)", 22, None, 213, None, None, None, None, None, 760,
        "Vakhshouri2019", "Table 2",
        "", "low"),
    PCM("PEG 600", 22, None, 127, None, None, None, 0.189, 1126, None,
        "Vakhshouri2019", "Table 1",
        "", "low"),
    PCM("Paraffin C13-C24", 23, None, 189, None, None, None, None, 900, None,
        "Vakhshouri2019", "Table 2",
        "melting point is the middle of a 2 C range", "low"),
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
    PCM("CaCl2.6H2O + MgCl2.6H2O", 25, None, 127, None, None, None, None, 1590, None,
        "Vakhshouri2019", "Table 1",
        "", "medium"),
    PCM("Rubitherm SP26E", 25.8, 24.6, 175, 2, 2, 0.5, 0.5, 1600, 1500,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP26E.mo",
        "", "medium"),
    PCM("Manganese nitrate hexahydrate", 25.8, None, 126, None, None, None, None, 1600, None,
        "Vakhshouri2019", "Table 1",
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
    PCM("n-octadecane (C18)", 28, None, 245, None, None, None, 0.148, None, 865,
        "Vakhshouri2019", "Table 2",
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
    PCM("Calcium chloride hexahydrate", 29.8, None, 191, None, None, None, None, 1802, None,
        "Vakhshouri2019", "Table 1",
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
    PCM("Capric acid", 31.5, None, 153, None, None, None, None, 862, None,
        "Comaschi", "Table 1.3",
        "", "low"),
    PCM("Axiotherm ATS 30", 31.7, 28.8, 172, 2, 2, 0.6, 0.6, 1383, 1300,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_30.mo",
        "", "medium"),
    PCM("n-nonadecane (C19)", 32, None, 222, None, None, None, 0.22, None, 830,
        "Vakhshouri2019", "Table 2",
        "", "low"),
    PCM("Rubitherm SP31", 32.1, 29.8, 195, 2, 2, 0.5, 0.5, 1350, 1300,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-07-12; Media_Rubitherm_SP/Rubitherm_SP31.mo",
        "", "medium"),
    PCM("Sodium sulfate decahydrate", 32.4, None, 248, None, None, None, None, 1490, None,
        "Vakhshouri2019", "Table 1",
        "", "medium"),
    PCM("Sodium carbonate decahydrate", 34, None, 247, None, None, None, None, 1485, None,
        "Comaschi", "Table 1.3",
        "", "medium"),
    PCM("Rubitherm RT35", 34.7, None, 129, 2, 2, 0.2, 0.2, 860, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-09-02; Media_Rubitherm_RT/Rubitherm_RT35.mo",
        "no freezing data in source", "low"),
    PCM("Disodium phosphate dodecahydrate", 35, None, 280, None, None, None, None, 1522, None,
        "Vakhshouri2019", "Table 1",
        "", "medium"),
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
    PCM("Iron(III) chloride hexahydrate", 36.5, None, 200, None, None, None, None, 1820, None,
        "Vakhshouri2019", "Table 1",
        "corrosive", "high"),
    PCM("n-henicosane (C21)", 40, None, 200, None, None, None, None, None, 778,
        "Vakhshouri2019", "Table 2",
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
    PCM("Paraffin C16-C28", 43, None, 189, None, None, None, None, 910, None,
        "Vakhshouri2019", "Table 2",
        "melting point is the middle of a 2 C range", "low"),
    PCM("Lauric acid", 43.6, None, 184, None, None, None, None, 867, None,
        "Vakhshouri2019", "Table 1",
        "", "low"),
    PCM("n-docosane (C22)", 44.5, None, 249, None, None, None, 0.2, None, 880,
        "Vakhshouri2019", "Table 2",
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
    PCM("Sodium thiosulfate pentahydrate", 48, None, 200, None, None, None, None, 1600, None,
        "Vakhshouri2019", "Table 1",
        "", "medium"),
    PCM("Rubitherm RT50", 48.3, None, 138, 2, 2, 0.2, 0.2, 880, 760,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT50.mo",
        "no freezing data in source", "low"),
    PCM("Paraffin C20-C33", 49, None, 189, None, None, None, None, 912, None,
        "Vakhshouri2019", "Table 2",
        "melting point is the middle of a 2 C range", "low"),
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
    PCM("D-Lactic acid", 52, None, 126, None, None, None, None, 1220, None,
        "Vakhshouri2019", "Table 1",
        "", "medium"),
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
    PCM("Paraffin C22-C45", 59, None, 189, None, None, None, None, 920, None,
        "Vakhshouri2019", "Table 2",
        "melting point is the middle of a 2 C range", "low"),
    PCM("Mg(NO3)2.6H2O + MgCl2.6H2O", 59, None, 144, None, None, None, 0.51, 1630, None,
        "Vakhshouri2019", "Table 1",
        "a similar 60:40 mix measured only 28 kJ/kg (Martinez2024)", "high"),
    PCM("Axiotherm ATP 60", 59.1, 58.9, 201, 2, 2, 0.2, 0.2, 889, 800,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_60.mo",
        "", "low"),
    PCM("Crodatherm 60", 59.5, 59.5, 181, 2.3, 1.4, 0.29, 0.27, 922, 821,
        "slPCMlib", "Croda datasheet, accessed 2023-02-28; Media_Croda_Crodatherm/Croda_Crodatherm_60.mo",
        "", "low"),
    PCM("PureTemp 60", 60, None, 220, 2, 2.4, 0.25, 0.15, 960, 870,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("n-octacosane (C28)", 61, None, 254, 1.9, 2.4, None, None, 803, None,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("Rubitherm RT65", 61.1, None, 124, 2, 2, 0.2, 0.2, 880, 780,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT65.mo",
        "no freezing data in source", "low"),
    PCM("Rubitherm RT62HC", 62.8, None, 210, 2, 2, 0.2, 0.2, 850, 840,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT62HC.mo",
        "no freezing data in source", "low"),
    PCM("n-nonacosane (C29)", 63, None, 239, 1.9, 2.5, None, None, 805, None,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("PureTemp 63", 63, None, 206, 1.9, 2.2, 0.25, 0.15, 920, 840,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("Rubitherm RT64HC", 63.2, 62.6, 237, 2, 2, 0.2, 0.2, 880, 780,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT64HC.mo",
        "", "low"),
    PCM("Palmitic acid", 64, None, 183, 2.1, 2.3, 0.26, 0.15, None, 850,
        "Martinez2024", "measured T, L and k; density and cp from its literature table",
        "literature latent heat is up to 222", "low", 152.7),
    PCM("n-triacontane (C30)", 65.4, None, 251, 1.9, 2.5, None, None, 806, None,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("PEG 6000", 66, None, 190, None, None, None, None, 1212, None,
        "Vakhshouri2019", "Table 1",
        "", "low"),
    PCM("Paraffin C21-C50", 67, None, 189, None, None, None, None, 930, None,
        "Vakhshouri2019", "Table 2",
        "melting point is the middle of a 2 C range", "low"),
    PCM("n-hentriacontane (C31)", 68, None, 242, 1.9, 2.5, None, None, 808, None,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("PureTemp 68", 68, None, 213, 1.9, 1.9, 0.25, 0.15, 960, 870,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("Rubitherm RT69HC", 69.0, 68.8, 191, 2, 2, 0.2, 0.2, 940, 840,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT69HC.mo",
        "", "low"),
    PCM("n-dotriacontane (C32)", 70, None, 266, 1.9, 2.4, None, None, 809, None,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("Aluminium nitrate nonahydrate", 70, None, 155, None, None, None, None, 1555, None,
        "Martinez2024", "Table 1",
        "", "medium"),
    PCM("Rubitherm RT70HC", 70.1, 69.7, 216, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT70HC.mo",
        "", "low"),
    PCM("Axiotherm ATP 70", 70.5, 69.8, 209, 2, 2, 0.2, 0.2, 889, 800,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_70.mo",
        "", "low"),
    PCM("Stearic acid", 70.5, None, 194, 1.6, 2.2, 0.26, 0.17, 848, None,
        "Martinez2024", "measured T, L and k; density and cp from its literature table",
        "literature latent heat is up to 222", "low", 156),
    PCM("n-tetratriacontane (C34)", 71, None, 268, 1.6, 2.4, None, None, 811, None,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("Rubitherm SP70", 71.2, 67.9, 121, 2, 2, 0.6, 0.6, 1500, 1300,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-11-24; Media_Rubitherm_SP/Rubitherm_SP70.mo",
        "", "medium"),
    PCM("n-tritriacontane (C33)", 72, None, 256, 1.9, 2.4, None, None, 810, None,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("Salt hydrate H 72", 72, None, 162, 2.3, 2.9, 0.32, 0.3, 1504, 1494,
        "Martinez2024", "Table 1",
        "", "medium"),
    PCM("Crodatherm 74", 74, None, 226, None, None, None, None, None, 858,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("Climator ClimSel C70", 74.6, 69.7, 100, 2.35, 2.8, 0.81, 0.81, 1700, 1700,
        "slPCMlib", "Climator Sweden AB datasheet, accessed 2022-10-14; Media_Climator/ClimSel_C70.mo",
        "", "medium"),
    PCM("n-pentatriacontane (C35)", 75, None, 257, 1.9, 2.5, None, None, 812, None,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("n-hexatriacontane (C36)", 76, None, 269, 1.9, 2.4, None, None, 814, None,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("Rubitherm RT82", 77.4, None, 144, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT82.mo",
        "no freezing data in source", "low"),
    PCM("Axiotherm ATP 78", 77.7, 77.6, 199, 2, 2, 0.2, 0.2, 889, 800,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATP/Axiotherm_ATP_78.mo",
        "", "low"),
    PCM("n-heptatriacontane (C37)", 78, None, 259, 1.8, 2.5, None, None, 815, None,
        "Martinez2024", "Table 1",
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
    PCM("n-octatriacontane (C38)", 79, None, 271, 1.8, 2.4, None, None, 815, None,
        "Martinez2024", "Table 1",
        "", "low"),
    PCM("n-nonatriacontane (C39)", 80, None, 271, 1.3, 2.5, None, None, 816, None,
        "Martinez2024", "Table 1",
        "", "low"),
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
    PCM("Xylitol", 95, None, 236, None, None, None, 0.4, 1520, None,
        "Vakhshouri2019", "Table 1",
        "did not refreeze in tests (Hohlein2017)", "high"),
    PCM("Rubitherm RT100HC", 100.8, 99.0, 133, 2, 2, 0.2, 0.2, 1000, 850,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT100HC.mo",
        "", "low"),
    PCM("Rubitherm RT100", 100.9, None, 184, 2, 2, 0.2, 0.2, 880, 770,
        "slPCMlib", "Rubitherm datasheet, accessed 2020-10-09; Media_Rubitherm_RT/Rubitherm_RT100.mo",
        "no freezing data in source", "low"),
    PCM("Oxalic acid", 105, None, 356, 1.62, 2.73, None, None, 1900, None,
        "Li2021", "Table 1",
        "toxic, corrosive", "high"),
    PCM("Rubitherm RT111HC", 111.1, 110.6, 190, 2, 2, 0.2, 0.2, 900, 800,
        "slPCMlib", "Rubitherm datasheet, accessed 2022-12-06; Media_Rubitherm_RT/Rubitherm_RT111HC.mo",
        "", "low"),
    PCM("LiCl-AlCl3 (17.5:82.5)", 114, None, 114, None, None, None, None, 2376, None,
        "Li2021", "Table 3",
        "", "high"),
    PCM("Magnesium chloride hexahydrate", 115.1, 112.3, 167, 1.83, 2.57, 0.7, 0.63, 1595.5, 1455.7,
        "Hohlein2017", "authors' measurements; Tf from 2.8 K supercooling of a 100 g sample",
        "up to 30 K supercooling in small samples", "medium"),
    PCM("Axiotherm ATS 115", 116.1, 115.0, 130, 2, 2, 0.6, 0.6, 1596, 1500,
        "slPCMlib", "Axiotherm datasheet, accessed 2023-03-28; Media_Axiotherm_ATS/Axiotherm_ATS_115.mo",
        "", "medium"),
    PCM("Erythritol", 118.1, 71.2, 353, 1.34, 2.87, 0.89, 0.33, 1440.4, 1289.1,
        "Hohlein2017", "authors' measurements; Tf from the larger-sample test",
        "freezes 47 K below melting unless seeded", "medium"),
    PCM("KCl-AlCl3 (21.6:78.4)", 128, None, 254, None, None, None, None, 2343, None,
        "Li2021", "Table 3",
        "", "high"),
    PCM("HDPE", 130, None, 255, 2.6, 2.15, 0.48, 0.44, 952, None,
        "Li2021", "Table 1",
        "", "low"),
    PCM("Phthalic anhydride", 131, None, 160, 1.85, 2.2, None, None, 1530, None,
        "Li2021", "Table 1",
        "irritant", "high"),
    PCM("Urea", 134, None, 250, 1.8, 2.11, 0.8, 0.6, 1320, None,
        "Li2021", "Table 1",
        "check that it survives repeated melting", "high"),
    PCM("LiNO3-KNO3 (31.7:68.3)", 135, None, 135.6, None, None, None, None, 1780, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("Maleic acid", 141, None, 385, 1.17, 2.08, None, None, 1590, None,
        "Li2021", "Table 1",
        "corrosive", "high"),
    PCM("2-Chlorobenzoic acid", 142, None, 164, 1.3, 1.6, None, None, 1544, None,
        "Li2021", "Table 1",
        "irritant", "high"),
    PCM("D-Xylose", 149, None, 216, None, None, None, None, 1530, None,
        "Li2021", "Table 1",
        "melts over 147-151 C; check stability", "high"),
    PCM("L-Xylose", 149, None, 213, None, None, None, None, 1530, None,
        "Li2021", "Table 1",
        "melts over 147-151 C; check stability", "high"),
    PCM("PureTemp 151", 151, None, 217, 2.1, 2.2, 0.25, 0.15, 1490, 1360,
        "Martinez2024", "Table 2",
        "", "low"),
    PCM("Adipic acid", 152, None, 260, 1.87, 2.72, None, None, 1360, None,
        "Martinez2024, Li2021", "Table 2 (L, density); Li Table 1 (cp)",
        "", "low"),
    PCM("LiNO3-NaNO3-KCl (55.4:4.5:40.1)", 160, None, 266, None, None, None, None, 1905, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("D-Mannitol", 168.9, None, 303, 1.62, 2.85, 0.5, 0.42, 1400, 1390,
        "Kim2014", "Table 1",
        "no freezing data in source; check supercooling", "medium"),
    PCM("Hydroquinone", 172, None, 258, 1.59, 1.64, None, None, 1300, None,
        "Li2021", "Table 1",
        "toxic", "high"),
    PCM("Galactitol", 178.9, None, 246, None, None, None, None, 1470, None,
        "Martinez2024", "Table 2",
        "another review gives 188 C and 352 kJ/kg", "medium"),
    PCM("LiNO3-LiCl-NaNO3 (47.9:1.4:50.7)", 180, None, 267, None, None, None, None, 1986, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("LiNO3-NaNO3 (57:43)", 193, None, 248.3, None, None, None, None, 1880, None,
        "Li2021", "Table 3",
        "a similar 49:51 mix measured only 62 kJ/kg (Martinez2024)", "high"),
    PCM("LiNO3-NaNO3-Sr(NO3)2 (45:47:8)", 200, None, 199, None, None, None, None, 1993, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("LiNO3-NaCl (87:13)", 208, None, 369, None, None, None, None, 1993, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("NaNO3-KNO3 (50:50 wt)", 212.7, None, 65, 1.4, None, 0.91, 0.56, 1920, None,
        "Martinez2024", "measured T, L and k; density and cp from its literature table",
        "literature latent heat is 101", "medium", 400),
    PCM("LiNO3-NaCl (93.6:6.4)", 220, None, 363, None, None, None, None, 1850, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("KNO3-NaNO3 eutectic", 222, None, 108, 1.355, 1.492, 0.3835, 0.4574, 2055, 1965,
        "Tombrink2022", "Table 4 (cites Bauer 2010; Schinke 1960)",
        "technical grade measured lower: 94 kJ/kg", "medium"),
    PCM("KCl-ZnCl2 (68.1:31.9)", 235, None, 198, None, None, None, None, 2480, None,
        "Li2021", "Table 3",
        "", "high"),
    PCM("Lithium nitrate", 250.1, None, 275, 1.8, None, 0.84, 0.58, 2380, None,
        "Martinez2024", "measured T, L and k; density and cp from its literature table",
        "literature latent heat is about 370", "medium", 400),
    PCM("LiNO3-Li2SO4 (98:2)", 255, None, 354, None, None, None, None, 2357, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("LiCl-LiOH (37:63)", 262, None, 485, None, None, None, None, 1550, None,
        "Li2021", "Table 3",
        "", "high"),
    PCM("ZnCl2", 280, None, 75, None, None, None, None, 2907, None,
        "Li2021", "Table 2",
        "", "high"),
    PCM("Sodium nitrate", 306, None, 178, 1.384, 1.655, 0.73, 0.514, 2113, 1908,
        "Tombrink2022", "Table 3 (cites Bauer 2012; Nagasaka 1991; Schinke 1960)",
        "", "medium"),
    PCM("NaOH", 318, None, 165, None, None, None, None, 2130, None,
        "Li2021", "Table 2",
        "", "high"),
    PCM("KNO3", 336, None, 116, None, None, None, None, 2110, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("Mg-Zn (46.3:53.7)", 341, None, 185, None, None, None, None, 4600, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("Mg-Zn (72:28)", 342, None, 155, None, None, None, None, 2850, None,
        "Vakhshouri2019", "Table 1",
        "", "medium"),
    PCM("NaCl-KCl (58:42)", 360, None, 119, None, None, None, None, 2084.4, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("LiF-LiCl-NaCl-KCl (1.8:39.9:8.3:50)", 368, None, 523, None, None, None, None, 2048, None,
        "Li2021", "Table 3",
        "", "high"),
    PCM("KOH", 380, None, 149.7, None, None, None, None, 2044, None,
        "Li2021", "Table 2",
        "", "high"),
    PCM("Zn-Al (96:4)", 381, None, 138, None, None, None, None, 6630, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("LiCl-LiF-Li2CO3-Li2SO4 (29:24:21:26)", 419, None, 387, None, None, None, None, 2252, None,
        "Li2021", "Table 3",
        "", "high"),
    PCM("Zn", 419, None, 112, None, None, None, None, 7140, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("KCl-Li2SO4-NaCl (29.6:53.8:16.6)", 420, None, 586.2, None, None, None, None, 2062, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("NaCl-Sr(NO3)2 (26.9:73.1)", 424, None, 244, None, None, None, None, 2062, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("NaBr-MgBr2 (45:55)", 431, None, 212, None, None, None, None, 3490, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("AgBr", 432, None, 48.8, None, None, None, None, 6473, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("MgCl2-NaCl (38.5:61.5)", 435, None, 351, None, None, None, None, 2480, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("Al-Mg-Zn (59:35:6)", 443, None, 310, None, None, None, None, 2380, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("LiI", 458, None, 109, None, None, None, None, 3490, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("LiOH", 462, None, 873, None, None, None, None, 1460, None,
        "Li2021", "Table 2",
        "", "high"),
    PCM("Al-Si-Sb (86.4:9.4:4.2)", 471, None, 471, None, None, None, None, 2700, None,
        "Li2021", "Table 4",
        "", "high"),
    PCM("Na2CO3-Li2CO3 (56:44)", 496, None, 370, None, None, None, None, 2320, None,
        "Li2021", "Table 3",
        "", "medium"),
    PCM("Mg-Al (34.65:65.35)", 497, None, 285, None, None, None, None, 2155, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("PbCl2", 501, None, 78.7, None, None, None, None, 5600, None,
        "Li2021", "Table 2",
        "", "high"),
    PCM("Al-Cu-Mg (60.8:33.2:6)", 506, None, 365, None, None, None, None, 3050, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("Al-Si-Cu-Mg (64.1:5.2:28:2.2)", 507, None, 374, None, None, None, None, 4400, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("Al-Si-Cu (68.5:5:26.5)", 525, None, 364, None, None, None, None, 2938, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("SrI2", 527, None, 57, None, None, None, None, 4550, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("Al-Cu-Sb (64.3:34:1.7)", 545, None, 331, None, None, None, None, 4000, None,
        "Li2021", "Table 4",
        "", "high"),
    PCM("Al-Cu (66.92:33.08)", 548, None, 372, None, None, None, None, 3600, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("LiBr", 550, None, 203, None, None, None, None, 3460, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("Al-Cu (82:18)", 550, None, 318, None, None, None, None, 3170, None,
        "Vakhshouri2019", "Table 1",
        "", "medium"),
    PCM("Al-Si-Mg (83.14:11.7:5.16)", 555, None, 485, None, None, None, None, 2500, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("Al-Si (87.76:12.24)", 557, None, 498, None, None, None, None, 2540, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("Al-Si-Cu (46.3:4.6:49.1)", 571, None, 406, None, None, None, None, 5560, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("Ba(NO3)2", 594, None, 209, None, None, None, None, 3230, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("LiCl", 610, None, 441, None, None, None, None, 2070, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("MgI2", 633, None, 93, None, None, None, None, 4430, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("Mg", 648, None, 365, None, None, None, None, 1740, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("NaF-MgF2 (75:25)", 650, None, 860, None, None, None, None, 2820, None,
        "Li2021", "Table 3",
        "", "high"),
    PCM("NaI", 661, None, 158, None, None, None, None, 3670, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("Al", 661, None, 388, None, None, None, None, 2700, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("Zn-Cu-Mg (49:45:6)", 703, None, 176, None, None, None, None, 8670, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("MgCl2", 714, None, 452, None, None, None, None, 2140, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("Cu-P (91:9)", 715, None, 134, None, None, None, None, 5600, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("Cu-Zn-P (69:17:14)", 720, None, 368, None, None, None, None, 7000, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("Cu-Si-Mg (56:27:17)", 765, None, 125, None, None, None, None, 7170, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("LiF-CaF2 (80.5:19.5)", 767, None, 816, None, None, None, None, 2390, None,
        "Li2021", "Table 3",
        "", "high"),
    PCM("NaCl", 800, None, 492, None, None, None, None, 2160, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("Cu-Si (80:20)", 803, None, 197, None, None, None, None, 6600, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("Cu-P-Si (83:10:7)", 840, None, 92, None, None, None, None, 6880, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("Na2CO3", 854, None, 275.7, None, None, None, None, 2533, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("Si-Mg-Ca (49:30:21)", 865, None, 305, None, None, None, None, 2250, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("K2CO3", 897, None, 235.8, None, None, None, None, 2290, None,
        "Li2021", "Table 2",
        "", "medium"),
    PCM("Si-Mg (56:44)", 946, None, 757, None, None, None, None, 1900, None,
        "Li2021", "Table 4",
        "", "medium"),
    PCM("NaF", 996, None, 794, None, None, None, None, 2558, None,
        "Li2021", "Table 2",
        "", "high"),
]


def _with_curves(pcm):
    if pcm.name in CURVES:
        melting, freezing = CURVES[pcm.name]
        return pcm._copy(melting_curve=melting, freezing_curve=freezing)
    if pcm.name in RANGES:
        return pcm._copy(melting_curve=glide(*RANGES[pcm.name]))
    return pcm


MATERIALS = [_with_curves(pcm) for pcm in MATERIALS]
