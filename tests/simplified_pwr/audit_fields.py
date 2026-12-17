#!/usr/bin/env python3
"""Independently recompute emitted nonlinear integrals and boundary fluxes."""
import argparse
import json
import pathlib
import numpy as np
import yaml
from analyze import field_values, quantities, prescribed_mass_inflow


def audit(directory):
    directory = pathlib.Path(directory)
    card = yaml.safe_load((directory/'input.yaml').read_text())
    systems = {s['name']: s for s in card['systems']}
    term = lambda name, kind: next(k for k in systems[name]['equation']['kernels'] if k['type'] == kind)['parameters']
    flow = term('fluid', 'EnergyFlux')
    heat = term('solid', 'FissionHeat')
    exchange = term('solid', 'Exchange')
    eps, resistance, gravity = [flow[k] for k in ['porosity', 'resistance', 'gravity']]
    n = card['meshes'][0]['nx']
    assert n == card['meshes'][0]['ny']
    arrays = {}
    for field in ['phi', 'Ts', 'Tf', 'p', 'u']:
        values, _ = field_values(directory/'run', field)
        arrays[field] = np.array([v for xy, v in sorted(values.items())]).reshape((n, n) if field == 'u' else (n+1, n+1))
    metrics = json.loads((directory/'run/metrics.json').read_text())
    q = quantities(metrics)
    hx, hz = 2./n, 3./n
    def integral(v):
        return float(hx*hz/4*np.sum(v[:-1, :-1]+v[1:, :-1]+v[:-1, 1:]+v[1:, 1:]))
    def at(field, a, b):
        v = arrays[field]
        return (1-a)*(1-b)*v[:-1, :-1]+a*(1-b)*v[1:, :-1]+(1-a)*b*v[:-1, 1:]+a*b*v[1:, 1:]
    def rho(theta): return 598.24+2.93*theta-.00836*theta**2
    def cp(theta): return 20600-126*theta+.2539*theta**2
    def pz(a):
        v = arrays['p']
        return ((1-a)*(v[:-1, 1:]-v[:-1, :-1])+a*(v[1:, 1:]-v[1:, :-1]))/hz
    ts, tf = arrays['Ts']-273.15, arrays['Tf']-273.15
    power = integral((1-eps)*heat['energy_per_fission']/heat['neutron_yield']*(18.90-1.04e-4*ts-.0104*tf)*arrays['phi'])
    solid_exchange = integral(exchange['alpha']*exchange['area_density']*(arrays['Ts']-arrays['Tf']))
    outlet = 0.
    for a in [0., 1.]:
        theta = at('Tf', a, 1.)[:, -1]-273.15
        mass = eps**2/resistance*(rho(theta)*gravity-pz(a)[:, -1])
        outlet += float(hx/2*np.sum(mass*cp(theta)*theta))
    velocity = np.zeros((n, n))
    points, weights = np.polynomial.legendre.leggauss(3)
    for a, wa in zip((points+1)/2, weights/2):
        for b, wb in zip((points+1)/2, weights/2):
            velocity += wa*wb*eps/resistance*(gravity-pz(a)/rho(at('Tf', a, b)-273.15))
    independent = dict(power=power, solid_exchange=solid_exchange, fluid_exchange=-solid_exchange, outlet_advection=outlet)
    observed = dict(power=q['solid.power'], solid_exchange=q['solid.heat_exchange'], fluid_exchange=q['fluid.heat_exchange'], outlet_advection=q['fluid.energy_outlet'])
    errors = {k: abs(v-observed[k])/max(abs(v), 1.) for k, v in independent.items()}
    velocity_error = float(np.max(abs(velocity-arrays['u'])))
    slopes = (arrays['Tf'][:, 1]-arrays['Tf'][:, 0])/hz
    gradient_integral = float(hx/2*np.sum(slopes[:-1]+slopes[1:]))
    boundary = dict(inlet_advection_from_pressure_gradient=q['fluid.energy_inlet'],
                    inlet_advection_from_prescribed_mass=prescribed_mass_inflow(directory/'run', metrics)*cp(290)*290,
                    inlet_conduction_from_temperature_gradient=eps*(.335+.0034*290-8.82e-6*290**2)*gradient_integral,
                    inlet_total_discrete_outward=-q['fluid.balance.dirichlet_reaction'],
                    inlet_discrete_remainder_after_gradient_advection=-q['fluid.balance.dirichlet_reaction']-q['fluid.energy_inlet'],
                    solid_wall_outward_discrete=-q['solid.balance.dirichlet_reaction'],
                    fluid_outlet_advection=q['fluid.energy_outlet'])
    return dict(directory=str(directory), grid=n, independent_integrals=independent, observed=observed,
                relative_errors=errors, velocity_Q0_max_absolute_error=velocity_error,
                boundary_energy_W_per_m=boundary,
                integration='Declared endpoint nodal power/exchange/outlet; tensor 3-point Gauss Q0 velocity',
                passed=max(errors.values()) < 1e-10 and velocity_error < 1e-10)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('directories', nargs='+')
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    rows = [audit(d) for d in args.directories]
    pathlib.Path(args.output).write_text(json.dumps(rows, indent=2))
    assert all(r['passed'] for r in rows)
    print('Independent nonlinear field integrals, Q0 velocity and separate boundary fluxes verified')
