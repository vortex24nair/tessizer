import math

import pytest

from tessizer import (
    MATERIALS, PCM, SOURCES, Store, add, find, glide, lever_rule, load, template,
)

JOB = dict(mode="heating", delivery=45, source=70, energy=36000, hours=4)


@pytest.fixture
def store():
    return Store(**JOB)


@pytest.fixture
def restore_materials():
    before = list(MATERIALS)
    yield
    MATERIALS[:] = before


def test_fits_need_no_change(store):
    assert store.fits()
    assert all(r.fits and not r.change for r in store.fits())
    assert all(r.change for r in store.near())
    assert len(store.rank()) == len(MATERIALS)


def test_closest_is_offered_when_nothing_fits():
    store = Store("heating", delivery=140, source=149, energy=360000, hours=3)
    assert not store.fits()
    assert not store.best().fits
    assert store.best().change


def test_filters(store):
    results = store.fits(max_volume=300, max_risk="low", sort="volume")
    assert results
    assert all(r.volume <= 300 and r.pcm.risk == "low" for r in results)
    assert [r.volume for r in results] == sorted(r.volume for r in results)


def test_cooling_source_must_be_colder():
    with pytest.raises(ValueError):
        Store("cooling", delivery=7, source=20, energy=18000, hours=3)


def test_find():
    assert find("RT35").name == "Rubitherm RT35"
    with pytest.raises(LookupError):
        find("Rubitherm")


def test_every_material_has_a_source():
    for pcm in MATERIALS:
        assert pcm.reference
        assert all(key in SOURCES for key in pcm.source.split(", "))


# Checked by hand and by simulation

SHARP = dict(melting_curve=None, freezing_curve=None)


def test_hand_solution():
    # 18,000 kJ of hot water at 40 C over 2 hours, from Rubitherm SP58.
    store = Store("heating", delivery=40, source=65, energy=18000, hours=2,
                  charge_hours=5, hold_hours=10, leak=0)
    r = store.size("SP58", **SHARP)
    stored = 2 * (57.4 - 45) + 0.9 * 218 + 2 * (60 - 57.4)
    assert stored == pytest.approx(226.2)
    assert r.mass == pytest.approx(18000 / stored)
    b = 2 * math.log(20 / 15) + 196.2 / 15 + 2 * math.log(15 / 5)
    assert r.ua_discharge == pytest.approx(r.mass * b / 3.6 / 2)
    b = 2 * math.log(20 / 7.6) + 196.2 / 7.6 + 2 * math.log(7.6 / 5)
    assert r.ua_charge == pytest.approx(r.mass * b / 3.6 / 5)


def test_without_specific_heat_by_hand():
    # Only latent heat, so the gap stays the same: 57 - 45 = 12 C out, 70 - 57 = 13 C in.
    pcm = PCM("x", melts=57, latent_heat=200, rho_solid=900, rho_liquid=800)
    r = Store(**JOB, melt_fraction=1, leak=0).size(pcm)
    assert r.mass == pytest.approx(36000 / 200)
    assert r.ua_discharge == pytest.approx(36000 / (12 * 4 * 3.6))
    assert r.ua_charge == pytest.approx(36000 / (13 * 8 * 3.6))
    assert r.tank_temperature == 57


def simulate(store, pcm, mass, ua):
    """The same store in small time steps, written without any of the package's maths."""
    low, high = store.melting_range
    sign = -1 if store.cooling else 1
    volume = mass / pcm.density / store.packing
    wall = store.insulation * 1.5 * math.pi * (4 * volume / math.pi) ** (2 / 3)
    f = store.melt_fraction
    hot_share = pcm.liquid_share(high, True)
    cold_share = min(pcm.liquid_share(low, False), hot_share)

    def share(t, melting):
        points = pcm.curve(melting)
        x = 0 if t <= points[0][0] else 1
        for (t1, x1), (t2, x2) in zip(points, points[1:]):
            if t1 < t <= t2:
                x = x1 + (x2 - x1) * (t - t1) / (t2 - t1)
        return min(max(x, cold_share), hot_share)

    def energy(t, x):
        liquid = f * x + (1 - f if store.cooling else 0)
        return (pcm.cp_solid * (t - pcm.melts)
                + liquid * (pcm.latent_heat + (pcm.cp_liquid - pcm.cp_solid) * (t - pcm.melts)))

    def table(melting):
        n = 20000
        rows = []
        for k in range(n + 1):
            t = low + (high - low) * k / n
            rows.append((energy(t, share(t, melting)), t))
        return rows

    def run(melting, start, stop, flow, hours=None):
        """Follow the energy up or down. Returns hours, final energy and leaked kJ."""
        rows, e, time, leaked, dt = table(melting), start, 0, 0, 0.002
        k = 0 if start < stop else len(rows) - 1
        while (e < stop if start < stop else e > stop) and time < (hours or 200):
            while k < len(rows) - 1 and rows[k][0] < e:
                k += 1
            while k > 0 and rows[k][0] > e:
                k -= 1
            t = rows[k][1]
            leak = wall * max(sign * (t - store.ambient), 0) * sign
            e += (flow(t) - leak) * dt * 3.6 / mass
            leaked += abs(leak) * dt * 3.6
            time += dt
        return time, e, leaked

    empty, full = energy(low, cold_share), energy(high, hot_share)
    if store.cooling:
        empty, full = full, empty
    up = not store.cooling
    charge = run(up, empty, full, lambda t: ua * (store.source - t))
    waited = run(not up, full, empty, lambda t: 0, store.hold_hours)
    discharge = run(not up, waited[1], empty, lambda t: ua * (store.delivery - t))
    delivered = abs(full - empty) * mass - waited[2] - discharge[2]
    return dict(charge_hours=charge[0], charging_loss=charge[2], waiting_loss=waited[2],
                discharge_hours=discharge[0], discharging_loss=discharge[2], energy=delivered)


@pytest.mark.parametrize("name, job", [
    ("SP58", dict(mode="heating", delivery=40, source=65)),
    ("HS58", dict(mode="heating", delivery=40, source=70)),
    ("ATP 60", dict(mode="heating", delivery=48, source=72, ambient=-10)),
    ("Erythritol", dict(mode="heating", delivery=60, source=135)),
    ("Water/ice", dict(mode="cooling", delivery=12, source=-8)),
    ("ClimSel C10", dict(mode="cooling", delivery=22, source=-4, ambient=35)),
])
def test_matches_step_by_step_simulation(name, job):
    store = Store(**job, energy=20000, hours=3, hold_hours=10, insulation=2)
    mass, ua = 120, 200
    result = store.performance(name, mass, ua=ua)
    for key, value in simulate(store, find(name), mass, ua).items():
        assert getattr(result, key) == pytest.approx(value, rel=0.005), key


def test_what_goes_in_comes_out():
    # Same energy along the melting and the freezing path, for every material.
    from tessizer.heat import path
    for pcm in MATERIALS:
        for idle_is_liquid in (False, True):
            low, high = pcm.fully_frozen - 5, pcm.fully_melted + 5
            up = path(pcm, low, high, True, 0.9, idle_is_liquid)[-1].heat
            down = path(pcm, low, high, False, 0.9, idle_is_liquid)[-1].heat
            assert up == pytest.approx(down), pcm.name


# Sizing

def test_sizing_and_performance_agree():
    store = Store(**JOB, overall_u=lambda c: 1 / (1 / 200 + 0.015 * c.changed / c.conductivity))
    for sized in store.fits():
        tested = store.performance(sized.pcm, sized.mass, area=sized.area)
        assert tested.discharge_hours == pytest.approx(sized.discharge_hours, rel=1e-4)
        assert tested.charge_hours == pytest.approx(sized.charge_hours, rel=1e-4)
        assert max(sized.discharge_hours / 4, sized.charge_hours / 8) == pytest.approx(1, rel=1e-4)
        assert sized.energy == pytest.approx(36000, rel=1e-5)


def test_constant_u_gives_area_from_ua(store):
    plain = store.size("HS58")
    with_u = Store(**JOB, overall_u=80).size("HS58")
    assert plain.area is None
    assert with_u.area == pytest.approx(plain.ua / 80)
    assert with_u.mass == pytest.approx(plain.mass)


def test_log_mean_difference_needs_less_area(store):
    def log_mean(c):
        if c.process == "charging":
            return c.difference
        return 10 / math.log((c.pcm_temperature - 35) / (c.pcm_temperature - 45))
    other = Store(**JOB, temperature_difference=log_mean)
    assert other.size("HS58").ua_discharge < store.size("HS58").ua_discharge


def test_area_needs_u(store):
    with pytest.raises(ValueError, match="overall_u"):
        store.performance("HS58", 200, area=10)
    assert store.performance("HS58", 200).power is None


# Leaks

def test_leaks_make_charging_harder():
    tight, leaky = (Store(**JOB, insulation=u).size("HS58") for u in (0.01, 5))
    assert leaky.charging_loss > tight.charging_loss
    assert leaky.ua_charge / leaky.mass > tight.ua_charge / tight.mass
    stored = leaky.energy + leaky.loss
    assert leaky.charging_energy == pytest.approx(stored + leaky.charging_loss)


def test_exchanger_too_small_to_charge():
    with pytest.raises(ValueError, match="too small"):
        Store(**JOB, insulation=20).performance("HS58", 200, ua=5)


def test_own_leak_and_surface():
    r = Store(**JOB, leak=10).size("HS58")
    assert r.waiting_loss == pytest.approx(10 * 12 * 3.6)
    assert r.discharging_loss == pytest.approx(10 * 4 * 3.6)
    assert Store(**JOB, surface=2).size("HS58").loss == pytest.approx(
        Store(**JOB, surface=lambda c: 2).size("HS58").loss)


def test_long_storage_waits_at_the_freezing_point():
    store = Store("heating", 40, 5e6, 100, 70, hold_hours=2000)
    r = store.size("HS58", **SHARP)
    assert r.tank_temperature == pytest.approx(54.8)
    assert r.energy == pytest.approx(5e6, rel=1e-5)


# Melting over a range

def test_wide_glide_only_partly_melts():
    base = dict(latent_heat=200, cp_solid=2, rho_solid=950, rho_liquid=900)
    wide = PCM("wide", melting_curve=glide(50, 70), **base)
    assert wide.melts == 60
    r = Store("heating", 40, 10000, 2, 70, leak=0).performance(wide, 100, ua=300)
    assert r.phase_change == pytest.approx(0.9 * 0.75)
    assert r.energy == pytest.approx(100 * (2 * 20 + 0.9 * 0.75 * 200))


def test_lever_rule():
    solidus, liquidus = [(0, 0), (50, 0.8), (100, 1)], [(0, 0), (100, 1)]
    curve = lever_rule(0.4, solidus, liquidus)
    assert curve[0][0] == pytest.approx(25, abs=2)
    assert curve[-1][0] == pytest.approx(40, abs=2)
    middle = PCM("mix", latent_heat=200, rho_solid=950, rho_liquid=900, melting_curve=curve)
    t = 32
    solid, liquid = 0.8 * 32 / 50, 0.32
    assert middle.liquid_share(t, True) == pytest.approx(
        (0.4 - solid) / (liquid - solid), abs=0.02)
    with pytest.raises(ValueError, match="swapped"):
        lever_rule(0.4, liquidus, solidus)


def test_lever_rule_with_eutectic():
    # Pure A melts at 100, eutectic at 20 C with 60% B, and no B dissolves in solid A.
    curve = lever_rule(0.3, [(20, 0), (100, 0)], [(20, 0.6), (100, 0)])
    assert curve[:2] == ((20, 0), (20, 0.5))
    assert curve[-1][0] == pytest.approx(60, abs=1.5)


def test_bad_curve():
    with pytest.raises(ValueError, match="melting_curve"):
        PCM("x", latent_heat=200, rho_solid=950, rho_liquid=900, melting_curve=[(50, 0), (40, 1)])


# Your own values

def test_overrides_stay_in_the_store(store):
    before = find("HS58").latent_heat
    mine = Store(**JOB, overrides={"HS58": {"latent_heat": 200, "k_solid": 1.5}})
    assert mine.size("HS58").pcm.latent_heat == 200
    assert mine.size("HS58").pcm.cp_solid == find("HS58").cp_solid
    ranked = {r.name: r for r in mine.rank()}
    assert ranked["PLUSS savE HS58"].pcm.latent_heat == 200
    assert find("HS58").latent_heat == before
    assert mine.size("HS58").mass == pytest.approx(store.size("HS58", latent_heat=200).mass)
    assert "Your value" in str(mine.size("HS58"))


def test_changing_the_melting_point_moves_the_curve():
    moved = find("SP58").change(melts=60)
    assert moved.fully_melted == pytest.approx(find("SP58").fully_melted + 2.6)
    assert find("SP58").change(**SHARP).fully_melted == 57.4
    with pytest.raises(ValueError, match="no value called"):
        find("SP58").change(latent=3)


def test_filled_in_values_follow_a_change():
    pcm = PCM("x", melts=57, latent_heat=200, rho_solid=900, rho_liquid=800, cp_solid=2)
    assert pcm.change(cp_solid=3).cp_liquid == 3


# Pressure

def test_ice_melts_lower_under_pressure():
    # The textbook value is close to -0.074 C per MPa.
    assert find("Water/ice").pressure_slope() == pytest.approx(-0.0745, abs=0.001)
    assert find("Water/ice").at_pressure(10101.325).melts == pytest.approx(-0.745, abs=0.01)


def test_pressure_setting(store):
    high = Store(**JOB, pressure=20000).size("HS58")
    assert high.pcm.melts > store.size("HS58").pcm.melts
    assert high.pressure == 20000
    own = Store(**JOB, pressure=1101.325).size("HS58", melting_slope=2)
    assert own.pcm.melts == pytest.approx(60.3)


# Tolerance

def test_tolerance():
    exact = Store(**JOB, insulation=3).size("HS58")
    for loose in ("5%", 500, {"mass": 5}, {"mass": "5%", "loss": 1000}):
        r = Store(**JOB, insulation=3, tolerance=loose).size("HS58")
        assert r.rounds < exact.rounds
        assert r.mass == pytest.approx(exact.mass, rel=0.1)


def test_bad_tolerance():
    for bad in ({"colour": 1}, "5", 0, {}, "x%"):
        with pytest.raises(ValueError, match="tolerance"):
            Store(**JOB, tolerance=bad)


def test_too_few_rounds():
    with pytest.raises(ValueError, match="settle"):
        Store(**JOB, max_rounds=2).size("HS58")


def test_functions_returning_the_defaults_change_nothing(store):
    same = Store(**JOB, insulation=lambda c: 0.3, ambient=lambda c: 20, margin=lambda c: 5,
                 packing=lambda c: 0.7, melt_fraction=lambda c: 0.9,
                 temperature_difference=lambda c: c.difference)
    others = {r.name: r for r in same.rank()}
    for a in store.rank():
        b = others[a.name]
        assert a.mass == pytest.approx(b.mass, rel=1e-3)
        assert a.ua == pytest.approx(b.ua, rel=1e-3)


def test_ambient_over_time_is_averaged():
    ramp = Store(**JOB, ambient=lambda c: 10 + 20 * c.hour / 16).size("HS58")
    assert ramp.loss == pytest.approx(Store(**JOB).size("HS58").loss, rel=0.01)


def test_bad_settings_are_named():
    with pytest.raises(ValueError, match="overall_u"):
        Store(**JOB, overall_u=lambda c: -1).best()
    with pytest.raises(ValueError, match="packing"):
        Store(**JOB, packing=1.5)
    with pytest.raises(ValueError, match="settle"):
        Store(**JOB, leak=lambda c: 10 * c.mass).size("HS58")


def test_own_score(store):
    ranked = store.fits(score=lambda r: -r.mass)
    assert [r.mass for r in ranked] == sorted(r.mass for r in ranked)


# Your own materials

def test_missing_values_are_filled_in_and_listed():
    pcm = PCM("My wax", melts=57, latent_heat=200, rho_solid=900, rho_liquid=800, cp_solid=2)
    assert pcm.cp_liquid == 2
    assert len(pcm.assumed) == 2
    assert pcm.energy_density == pytest.approx(160)


def test_wrong_units_are_caught():
    with pytest.raises(ValueError, match="kJ/kg"):
        PCM("x", melts=57, latent_heat=200000, rho_solid=900, rho_liquid=800)
    with pytest.raises(ValueError, match="kg/m3"):
        PCM("x", melts=57, latent_heat=200, rho_solid=900, rho_liquid=0.8)


def test_csv(tmp_path, store, restore_materials):
    path = tmp_path / "mine.csv"
    template(path)
    header = path.read_text().strip().split(",")
    assert header[1] == "melts (C)"
    path.write_text("name,Melts (C),latent_heat (kJ/kg),rho_liquid,rho_solid\n"
                    "Wax A,57,400,900,950\n,,,,\nWax B,60,150,800,900\n")
    mine = load(path)
    assert [pcm.name for pcm in mine] == ["Wax A", "Wax B"]
    before = len(MATERIALS)
    add(*mine)
    add(*mine)
    assert len(MATERIALS) == before + 2
    assert store.size("Wax A").mass > 0
    assert "Wax A" in [r.name for r in store.fits()]
    assert len(store.rank(materials=mine)) == 2


def test_european_csv(tmp_path):
    path = tmp_path / "mine.csv"
    path.write_text("\ufeffname;melts;latent_heat;rho_solid;rho_liquid\nWax;57,5;200;900;800\n", encoding="utf-8")
    assert load(path)[0].melts == 57.5


def test_csv_errors_give_the_row(tmp_path):
    path = tmp_path / "mine.csv"
    path.write_text("name,melts,latent_heat,rho_solid,rho_liquid\nWax,57,200,900,800\nBad,hot,200,900,800\n")
    with pytest.raises(ValueError, match="row 3: melts"):
        load(path)
    path.write_text("name,melting\nWax,57\n")
    with pytest.raises(ValueError, match="unknown column melting"):
        load(path)


# The database

def test_names_are_unique():
    names = [pcm.name.lower() for pcm in MATERIALS]
    assert len(names) == len(set(names))


def test_every_material_can_be_sized():
    for pcm in MATERIALS:
        high = pcm.melts + 10
        if pcm.max_temperature is not None:
            assert pcm.max_temperature >= pcm.melts + 5, pcm.name
            high = min(high, pcm.max_temperature)
        store = Store("heating", pcm.freezing_point - 10, 36000, 4, high)
        assert store.size(pcm).energy == pytest.approx(36000, rel=1e-5)


@pytest.mark.parametrize("mode, step", [("heating", 25), ("cooling", -18)])
def test_every_ranking_works(mode, step):
    for delivery in range(-55, 320, 11):
        store = Store(mode, delivery, 36000, 4, delivery + step)
        ranked = store.rank()
        assert len(ranked) == len(MATERIALS)
        for r in ranked:
            assert r.energy == pytest.approx(36000, rel=1e-5), r.name
            assert r.phase_change > 0.3, r.name


def test_highest_temperature_is_respected():
    salt = PCM("My salt", melts=32, latent_heat=200, rho_solid=1500, rho_liquid=1400, max_temperature=60)
    hot = Store("heating", delivery=20, source=70, energy=36000, hours=4)
    with pytest.raises(ValueError, match="60"):
        hot.size(salt)
    result = hot.rank(materials=[salt])[0]
    assert result.source == 60
    assert not result.fits


def test_materials_missing_a_property_are_left_out_and_named():
    plates = Store(**JOB, overall_u=lambda c: 1 / (1 / 200 + 0.015 * c.changed / c.conductivity))
    ranked = plates.rank()
    assert ranked.skipped
    assert len(ranked) + len(ranked.skipped) == len(MATERIALS)
    assert "left out" in str(plates.fits())


def test_csv_with_a_melting_range(tmp_path):
    path = tmp_path / "mine.csv"
    path.write_text("name,melts_start,melts_end,latent_heat,rho_solid,rho_liquid\nWax,50,60,200,900,800\n")
    wax = load(path)[0]
    assert wax.melts == 55
    assert wax.liquid_share(52, True) == pytest.approx(0.2)


# Volume

def test_growth_when_melting(store):
    r = store.performance("SP58", 100)
    assert r.solid_volume == pytest.approx(100 / 1300 * 1000)
    assert r.liquid_volume == pytest.approx(100 / 1200 * 1000)
    assert r.growth == pytest.approx(r.liquid_volume - r.solid_volume)
    assert "Growth, melting" in str(r)


def test_ice_shrinks_when_melting():
    r = Store("cooling", delivery=12, source=-6, energy=50000, hours=6).size("Water/ice")
    assert r.growth < 0


def test_store_holds_the_larger_volume(store):
    for r in store.rank():
        assert r.volume * 0.7 == pytest.approx(max(r.solid_volume, r.liquid_volume))


def test_both_densities_are_required():
    with pytest.raises(ValueError, match="both rho_solid and rho_liquid"):
        PCM("x", melts=57, latent_heat=200, rho_solid=900)
    assert all(pcm.rho_solid and pcm.rho_liquid for pcm in MATERIALS)
