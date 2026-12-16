"""Factorial screening, units: hours, Celsius, kPa, grams, RH fractions."""
import csv
import itertools
import json
import subprocess
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
FACTORS = dict(initial_rh=[50,90], cold_c=[5,20], outside_rh=[50,95],
               pressure_kpa=[75,101.3], exchanges_day=[0,0.1],
               capacity_pct=[10,15], capacity_ratio=[0.7,1],
               uptake_hours=[1,12], wall_hours=[0.5,4], equipment_hours=[2,12],
               ingress_g_day=[0,0.05], materials_g=[0,0.5])
grid = np.array(list(itertools.product(*FACTORS.values())))
(initial, cold, humidity, pressure, exchange, capacity, ratio, kinetics,
 wall_tau, core_tau, ingress, materials) = grid.T
volume = 0.0625
target = 0.40


def saturation(t):
    # ASHRAE liquid-water equation, Pa, evaluated above freezing.
    k = t + 273.15
    return np.exp(-5800.2206/k + 1.3914993 - 0.048640239*k
                  + 4.1764768e-5*k**2 - 1.4452093e-8*k**3 + 6.5459673*np.log(k))


def vapor(t, rh):
    return volume * 1000 * rh * saturation(t) / (461.52 * (273.15+t))


def baseline():
    cases = []
    for i in range(len(grid)):
        fields = dict(L=500,W=500,H=250,T=25,RH=initial[i],target=40,
                      cap=capacity[i],reserve=2,ach=exchange[i],leak=ingress[i],pack=materials[i])
        stages = [[2,35,humidity[i],101.3],[5,cold[i],humidity[i],pressure[i]]]
        cases.append(dict(fields=fields, stages=stages))
    result = subprocess.run(['node',str(ROOT/'baseline.cjs')],input=json.dumps(cases),
                            text=True,capture_output=True,check=True)
    return np.asarray(json.loads(result.stdout)).T


def simulate(masses, dt):
    # Columns are independent candidate dry masses for each scenario.
    wall = air = core = 25.
    gas = 101.3 / 298.15
    water = vapor(25, initial/100)[:, None] + np.zeros_like(masses)
    budget = water.copy()
    bound = np.zeros_like(water)
    liquid = np.zeros_like(water)
    peak = np.zeros_like(water)
    wet = np.zeros_like(water)
    residual = 0.
    usable = masses * (capacity * ratio / 100)[:,None]
    mixing = -np.expm1(-exchange*dt/24)
    for step in range(round(168/dt)):
        hour = step*dt
        ambient, p = (35.,101.3) if hour < 48 else (cold,pressure)
        wall = ambient + (wall-ambient)*np.exp(-dt/wall_tau)
        core = wall + (core-wall)*np.exp(-dt/core_tau)
        air = (wall+core)/2
        next_gas = p/(273.15+air)
        # Incoming gas has the outdoor vapor mole fraction.
        outside = vapor(ambient,humidity/100)*(ambient+273.15)/(air+273.15)
        change = np.minimum(next_gas/gas-1,0)[:,None]*water
        change += (np.maximum(1-gas/next_gas,0)*outside)[:,None]
        gas = next_gas
        change += mixing[:,None]*(outside[:,None]-water-change)
        change += ((ingress + materials/7)*dt/24)[:,None]
        water += change
        budget += change
        saturated = vapor(air,1)[:,None]
        # Linear equilibrium loading near target, capped at 1.5 times usable.
        # Exact relaxation for a closed linear vapor/sorbent pair.
        slope = usable/(target*saturated)
        equilibrium = np.minimum(1.5*usable,(bound+water)*slope/(1+slope))
        transfer = (equilibrium-bound)*(-np.expm1(-(1+slope)*dt/kinetics[:,None]))
        bound += transfer
        water -= transfer
        limit = saturated*(saturation(np.minimum(wall,core))/saturation(air))[:,None]
        film = np.maximum(-liquid,water-limit)
        liquid += film
        water -= film
        wet = np.maximum(wet,liquid)
        if hour+dt >= 6:
            peak = np.maximum(peak,water/saturated)
        residual = max(residual,np.max(np.abs(water+bound+liquid-budget)))
        assert np.min(water) >= -1e-10 and np.min(bound) >= -1e-10
    assert residual < 1e-9 and np.isfinite(peak).all()
    passed = (peak <= target+1e-10) & (wet < 1e-9)
    print('step',dt,'mass residual',residual,'failures',sum(~passed[:,0]))
    return passed,peak,wet


if __name__ == '__main__':
    shown, report = baseline()
    assert len(shown)==4096 and np.all(shown>0)
    factors = np.array([1,1.25,1.5,2,3,5,10])
    coarse,_,_ = simulate(shown[:,None],0.25)
    passed,peak,wet = simulate(shown[:,None]*factors,0.125)
    finer,high,film = simulate(shown[:,None],0.0625)
    stable = (coarse[:,0]==finer[:,0]) & (passed[:,0]==finer[:,0])
    fine_factors = np.array([1,1.25,1.5,2])
    fine,high,film = simulate(shown[:,None]*fine_factors,1/32)
    stable &= fine[:,0] == finer[:,0]
    bad = stable & ~finer[:,0]
    print('stable failures',bad.sum(),'unstable',sum(~stable),'wet',sum(film[:,0]>1e-9))
    for name,values in zip(FACTORS,grid.T):
        print(name,[(float(v),int(sum(bad & (values==v)))) for v in np.unique(values)])
    with (ROOT/'results.csv').open('w',newline='',encoding='utf-8-sig') as f:
        out = csv.writer(f)
        out.writerow([*FACTORS,'screen_g','report_g','peak_RH_pct_after_6h','max_liquid_g',
                      'status','first_passing_multiplier_1.875min'])
        for i,row in enumerate(grid):
            options = fine_factors[fine[i]]
            status = 'sensitive' if not stable[i] else ('fail' if bad[i] else 'pass')
            out.writerow([*row,shown[i],report[i],round(high[i,0]*100,5),
                          round(film[i,0],7),status,options[0] if len(options) else 'none'])
