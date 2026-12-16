"""Calibrated sensitivity sweep. Run from this folder with Python + NumPy and Node."""
from simulate import *
from collections import Counter

# Fixed dry-basis equilibrium uptake and first-order rate fitted in Materials
# 15 (2022) 6031, Table 1, subsets 1b, 2b, at 23 C.
k40 = np.mean([0.851, 0.819])
q40 = 0.176
# Each tuple is (equilibrium at 40%, k per hour, initial water g/g dry).
# Original vectors in the first two cases enable paired one-factor comparisons.
profiles = {
    'rate_only': (capacity*ratio/100,k40,0),
    'capacity_only': (q40,1/kinetics,0),
    'dry_23C': (q40,k40,0),
    'preloaded_20RH': (q40,k40,0.080),
    'preloaded_30RH': (q40,k40,0.126),
    'slow_packet': (q40,k40/10,0),
    'slow_preloaded_20RH': (q40,k40/10,0.080),
    'slow_preloaded_30RH': (q40,k40/10,0.126),
}

def sweep():
    old = list(csv.DictReader((ROOT/'results.csv').open(encoding='utf-8-sig')))
    shown, report = baseline()
    assert np.all(shown == [float(r['screen_g']) for r in old])
    assert np.array_equal(grid, [[float(r[k]) for k in FACTORS] for r in old])
    prior = np.array([r['status'] for r in old])
    assert sum(prior == 'fail') == 93
    with (ROOT/'paired.csv').open('w',newline='',encoding='utf-8-sig') as all_file, \
         (ROOT/'original93.csv').open('w',newline='',encoding='utf-8-sig') as subset:
        writers = [csv.writer(f) for f in (all_file,subset)]
        for out in writers:
            out.writerow(['id','profile','old_status','screen_g','old_peak_pct','new_peak_pct',
                          'max_film_g','status','q40','k_h','initial_loading',*FACTORS])
        for name,(q,k,preload) in profiles.items():
            q,k = np.broadcast_arrays(q+np.zeros_like(shown),k+np.zeros_like(shown))
            use_curve = not name.endswith("_only")
            coarse,_,_ = calibrated(shown[:,None],1/8,q,k,preload,use_curve)
            fine,peak,film = calibrated(shown[:,None],1/32,q,k,preload,use_curve)
            state = np.where(coarse != fine,'sensitive',np.where(fine,'pass','fail'))[:,0]
            print(name,Counter(state.tolist()),Counter(state[prior=='fail'].tolist()),flush=True)
            for i,values in enumerate(grid):
                row = [i+1,name,prior[i],shown[i],old[i]['peak_RH_pct_after_6h'],
                       round(100*peak[i,0],5),round(film[i,0],8),state[i],q[i],k[i],preload,*values]
                writers[0].writerow(row)
                if prior[i]=='fail':
                    writers[1].writerow(row)

# Table 1, adsorption endpoints; 30% from return branch.
# Hold capacity flat above 80%, no extrapolated growth.
rh_nodes = np.array([0,.1,.2,.3,.4,.5,.6,.7,.8,1.])
q_nodes = np.array([0,.041,.080,.126,.176,.238,.300,.333,.343,.343])
slopes = np.diff(q_nodes)/np.diff(rh_nodes)
offsets = q_nodes[:-1]-slopes*rh_nodes[:-1]

def calibrated(masses, dt, q, k, preload, nonlinear=True):
    # Columns are independent candidate dry masses for each scenario.
    wall = air = core = 25.
    gas = 101.3 / 298.15
    water = vapor(25, initial/100)[:, None] + np.zeros_like(masses)
    budget = water + masses*preload
    bound = masses*preload
    liquid = np.zeros_like(water)
    peak = np.zeros_like(water)
    wet = np.zeros_like(water)
    residual = 0.
    usable = masses * q[:,None]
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
        # Implicit mass-conserving solve for the measured adsorption branch.
        # The two rate/capacity ablations retain the original linear isotherm.
        if nonlinear:
            alpha = dt*k[:,None]
            total = water+bound
            rhs = water + alpha*total
            scale = (1+alpha)*saturated
            weight = alpha*masses
            # Locate the piecewise linear segment using monotonicity.
            lower = np.zeros_like(water,dtype=int)
            for jump in (4,2,1):
                j = lower+jump
                lower += jump*(rhs >= scale*rh_nodes[j]+weight*q_nodes[j])
            lower += (rhs >= scale*rh_nodes[8]+weight*q_nodes[8])
            gradient = slopes[lower]
            new_rh = (rhs-weight*offsets[lower])/(scale+weight*gradient)
            transfer = water-new_rh*saturated
        else:
            slope = usable/(target*saturated)
            equilibrium = np.minimum(1.5*usable,(bound+water)*slope/(1+slope))
            transfer = (equilibrium-bound)*(-np.expm1(-(1+slope)*dt*k[:,None]))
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



if __name__ == "__main__":
    sweep()
    # Exclude the old surrogate kinetics and derating axes, then expand
    # 1024 distinct input sets across 6 initial loadings and 4 rates.
    rates = [k40,0.715,k40/3,k40/10]
    starts = [0,.041,.080,.100,.126,.15]
    shown = baseline()[0]
    with (ROOT/'expanded.csv').open('w',newline='',encoding='utf-8-sig') as f:
        writer = csv.writer(f)
        writer.writerow(['id','initial_loading','k_h','screen_g','peak_pct','film_g','status'])
        for start in starts:
            k_by_id = np.select([(ratio==.7)&(kinetics==1),(ratio==.7)&(kinetics==12),(ratio==1)&(kinetics==1)],rates[:3],default=rates[3])
            coarse,_,_ = calibrated(shown[:,None],1/8,np.full_like(shown,q40),k_by_id,start)
            fine,peak,film = calibrated(shown[:,None],1/32,np.full_like(shown,q40),k_by_id,start)
            for i in range(len(grid)):
                status = 'sensitive' if coarse[i,0]!=fine[i,0] else ('pass' if fine[i,0] else 'fail')
                writer.writerow([i+1,start,k_by_id[i],shown[i],round(100*peak[i,0],5),round(film[i,0],8),status])
