internal_code = """
import numpy as np
from codegen import DIIS

#load data from compressed file
data = np.load(mints)

f, g, e = data['f'], data['g'], data['e']
nele, charge = data['m']
reference, nuclear = data['r']
basis, converged, units = data['t']

print('...data recovered for H_{2}O in ', basis, ' basis\\n')
print('---        Coupled-cluster at ', method, ' level       ---')

#occupation slices
o, v, n = slice(None, nele), slice(nele, None), np.newaxis

#reciprocal D tensors
d =  [1.0 / (-e[v,n]+e[n,o])]
d += [1.0 / (-e[v,n,n,n]-e[n,v,n,n]+e[n,n,o,n]+e[n,n,n,o])]
d += [1.0 / (-e[v,n,n,n,n,n]-e[n,v,n,n,n,n]-e[n,n,v,n,n,n]+e[n,n,n,o,n,n]+e[n,n,n,n,o,n]+e[n,n,n,n,n,o])]
d += [1.0 / (-e[v,n,n,n,n,n,n,n]-e[n,v,n,n,n,n,n,n]-e[n,n,v,n,n,n,n,n]-e[n,n,n,v,n,n,n,n]+
              e[n,n,n,n,o,n,n,n]+e[n,n,n,n,n,o,n,n]+e[n,n,n,n,n,n,o,n]+e[n,n,n,n,n,n,n,o])]
              
#Hartree-Fock energy
hf_energy = 1.0 * np.einsum('ii', f[o, o]) -0.5 * np.einsum('ijij', g[o, o, o, o])
print('Hartree-Fock electronic energy {: 5.10f}  Total energy {: 5.10f}'.format(hf_energy, hf_energy + nuclear))
print()

#check against reference value
if not np.isclose(reference, hf_energy): print('Critical data error')

#amplitude initialisation
t1 = f[v,o] * d[0]
t2 = g[v,v,o,o] * d[1]
t3 = np.zeros(d[2].shape) * d[2]
t4 = np.zeros(d[3].shape) * d[3]

#initiate loop
cycle_energy =  [cc_e(f, g, o, v, ts=t1,td=t2,tt=t3,tq=t4)]
cycles, tol = 50, 1e-10

#amplitude defaults
singles, doubles, triples, quadruples = [None]*4  

print("   cycle    energy       convergence")
print("---------------------------------------")

if use_diis:
    filter = {'ccd':[1], 'lccd':[1],'ccsd':[0,1],'qcisd':[0,1],'ccsdt':[0,1,2],'ccsdt-1a':[0,1,2],'ccsdt-1b':[0,1,2],
              'ccsdtq':[0,1,2,3], 'lccsd':[0,1], 'cc3':[0,1,2], 'ccsd(t)':[0,1]}
    diis = DIIS(filter[method], 6, [t1, t2, t3, t4])

for cycle in range(cycles):

    if use_diis: diis.add([t1, t2, t3, t4])

    #update amplitudes
    if method not in ['ccd', 'lccd']: singles = cc_s(f, g, o, v, ts=t1,td=t2,tt=t3,tq=t4) * d[0] + t1
    doubles = cc_d(f, g, o, v, ts=t1,td=t2,tt=t3,tq=t4) * d[1] + t2
    if method in ['ccsdt', 'ccsdt-1a', 'ccsdt-1b', 'ccsdt-2','ccsdtq','cc3']: triples = cc_t(f, g, o, v, ts=t1,td=t2,tt=t3,tq=t4) * d[2] + t3
    if method == 'ccsdtq': quadruples = cc_q(f, g, o, v, ts=t1,td=t2,tt=t3,tq=t4) * d[3] + t4
  
    #recalculate energy
    cycle_energy.append(cc_e(f, g, o, v, ts=singles,td=doubles,tt=triples, tq=quadruples))
    delta_e = np.abs(cycle_energy[-2] - cycle_energy[-1])

    #convergence test
    if delta_e < tol:

        print()
        print('Final energy correction {: 5.10f} {}'.format(cycle_energy[-1],  units))
        t = 0
        if method == 'ccsd(t)':
            t = perturbative_triples(f, g, o, v, d[2], singles, doubles)
            print('Perturbative correction {: 5.10f} {}'.format(t, units))
            cycle_energy[-1] += t
        print('Final corrected energy {: 5.10f} {}'.format(cycle_energy[-1] + hf_energy + nuclear, units))
        
        break
    else:
        if use_diis:
            t1, t2, t3, t4 = diis.build([singles, doubles, triples, quadruples])
        else:
            t1, t2, t3, t4 = singles, doubles, triples, quadruples
                
        last_cycle_energy = cycle_energy
        print(" {: 5d}  {: 5.10f}\t{: 5.10f}".format(cycle, cycle_energy[-1], delta_e))
        
else:
    print("Did not converge")
    exit('cc failed')
"""

if __name__ == "__main__":

    from codegen import code
    import time

    print_file = False

    #===================================
    #       Define method here         =
    #===================================
    method = 'ccsdt'
    
    subs = code(method, optimize='einsum_path')

    #read the produced code in code class variable python
    external_code = ''
    for source in subs.python.values():
        external_code += source + '\n\n'

    #define executable variables and exec'ute'
    data = {'mints': 'h2o.npz', 'method': method, 'molecule': 'H2O', 'use_diis': True}
    t = [time.time()]

    exec(external_code+internal_code,{},data)

    #compare with reference energies
    hirata = {'ccd': -0.0498521356, 'ccsd': -0.0501273286, 'ccsdt': -0.0502322580, 'ccsdtq':-0.0502556616,
              'lccd': -0.0505753360, 'lccsd': -0.0508915694, 'qcisd': -0.0501452655, 'cc3': -0.0502023213,
              'ccsdt-1a': -0.0502039462, 'ccsdt-1b': -0.0502031356, 'ccsd(t)': -0.0502023706}

    delta_reference = data['cycle_energy'][-1] - hirata[method]
    print('\nReference energy delta is {:5.8f}'.format(delta_reference))

    t += [time.time()]
    #elapsed time
    print('\nElapsed time is {: 5.3f} s'.format(t[1]-t[0]))

    #if you want a file of the external code
    if print_file: subs.code_file(method)
    
