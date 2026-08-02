internal_code="""
import numpy as np
from codegen import anti_symmetric
global np, anti_symmetric

class solver(object):

    def __init__(self, method, mints, amplitudes, roots=18, cycles=70, tol=1e-7):


        self.method, self.ion = method[0], method[1]
        self.roots, self.cycles, self.tol = roots, cycles, tol

        #for integer range of roots or list for specific ones
        if type(self.roots) == int : self.root_list = [i for i in range(roots)]
        if type(self.roots) == list:
            self.root_list = roots
            self.roots = max(max(roots)+1, 10)

        #get pre-computed values
        self.load_data(mints, amplitudes)

        if self.ion == 'ee':
            if self.method == 'ccsd'   : self.matvec = eom_ccsd_ee
            if self.method == 'ccsdt'  : self.matvec = eom_ccsdt_ee
            if self.method == 'ccsdtq' : self.matvec = eom_ccsdtq_ee
            if self.method == 'ccsd(2)': self.matvec = eom_ccsd2_ee
        if self.ion == 'ip':
            if self.method  == 'ccsd'  : self.matvec = eom_ccsd_ip
            if self.method  == 'ccsdt' : self.matvec = eom_ccsdt_ip
            if self.method  == 'ccsdtq': self.matvec = eom_ccsdtq_ip
        if self.ion == 'ea':
            if self.method  == 'ccsd'  : self.matvec = eom_ccsd_ea
            if self.method  == 'ccsdt' : self.matvec = eom_ccsdt_ea
            if self.method  == 'ccsdtq': self.matvec = eom_ccsdtq_ea
            
        #Davidson targeted solve
        self.values, self.vectors, self.r0 = self.solve()
  
    def load_data(self, fm, fa):
       
        #get Hartree-Fock data from npz file
        data = np.load(fm)
        self.f, self.g, e = data['f'], data['g'], data['e']
        nele, charge = data['m']
        reference, nuclear = data['r']
        basis, converged, units = data['t']

        #get the ccsd amplitudes from an npz file and initial guess CI vectors
        data = np.load(fa)   
        self.ts, self.td, self.tt, self.tq = data['ts'], data['td'], data['tt'], data['tq']
        omega, c = data['cis_energy'], data['cis_vectors']

        #get occupations and slices
        nocc, nvir = nele, self.f.shape[0] - nele
        o, v, n = slice(None, nele), slice(nele, None), np.newaxis

        #check order of orbitals
        if self.ts.shape != (nvir, nocc):
            print('Incompatible shapes - expected [v,o]')

        print('...CCSD amplitudes and CI eigens recovered for H_{2}O')
        print('...data recovered for H_{2}O in ', basis, ' basis\\n')
        print('---        EOM coupled-cluster at ', self.method, ' level for ', end='')
        print({'ee': 'electron-excitation', 'ip': 'ionisation potential', 'ea': 'electron affinity'}[self.ion],'     ---')

        #energy deltas
        d =  [1.0 / (-e[v,n]+e[n,o])]
        d += [1.0 / (-e[v,n,n,n]-e[n,v,n,n]+e[n,n,o,n]+e[n,n,n,o])]
        d += [1.0 / (-e[v,n,n,n,n,n]-e[n,v,n,n,n,n]-e[n,n,v,n,n,n]+e[n,n,n,o,n,n]+
                      e[n,n,n,n,o,n]+e[n,n,n,n,n,o])]
        d += [1.0 / (-e[v,n,n,n,n,n,n,n]-e[n,v,n,n,n,n,n,n]-e[n,n,v,n,n,n,n,n]-e[n,n,n,v,n,n,n,n]+
                      e[n,n,n,n,o,n,n,n]+e[n,n,n,n,n,o,n,n]+e[n,n,n,n,n,n,o,n]+e[n,n,n,n,n,n,n,o])]
                                            
        self.o, self.v, self.d = o, v, d

        self.skew = anti_symmetric(nocc, nvir, self.ion)
        self.seed(omega, c)

        if self.method == 'ccsd(2)':
            self.ts = np.zeros_like(self.ts)
            self.td = self.g[v,v,o,o] * d[1]
        
    def seed(self, omega, c):

        span = self.skew.blocks['c']['d']
        if 't' in self.method: span += self.skew.blocks['c']['t']
        if 'q' in self.method: span += self.skew.blocks['c']['q']

        if self.ion == 'ee':
            #sort for smallest eigenvalue
            idx = np.argsort(omega)

            #sort eigensolution
            omega = omega[idx]
            c = c[:, idx]                     

            #orthogonalise vectors
            R0, _ = np.linalg.qr(c[:, :self.roots])   
            
            self.omega = omega[:self.roots]
            
            self.R0 = np.vstack((R0, np.zeros((span, R0.shape[1]))))
            
        if self.ion == 'ip':
            self.R0 = np.zeros((self.skew.blocks['c']['s']+ span, self.roots))
            for n in range(self.roots):
                self.R0[self.skew.blocks['c']['s'] - n - 1, n] = 1.0
        if self.ion == 'ea':
            self.R0 = np.zeros((self.skew.blocks['c']['s']+ span, self.roots))
            for n in range(self.roots):
                self.R0[n, n] = 1.0
         
    def solve(self):

        span = [self.skew.blocks['c']['s'], self.skew.blocks['c']['s'] +  self.skew.blocks['c']['d'],
                self.skew.blocks['c']['s'] +  self.skew.blocks['c']['d'] + self.skew.blocks['c']['t']]

        k = len(self.root_list)
        values, vectors, r0 = np.zeros(k), np.zeros((self.R0.shape[0],k)), np.zeros(k)

        for k, root in enumerate(self.root_list):

            # Initial values
            b = self.R0[:, root].reshape(-1, 1)

            rs   = self.skew.expand(b[:,0][:self.skew.blocks['c']['s'] ])
            if self.method in 'ccsd,ccsd(2)':
                rd = self.skew.expand(b[:,0][self.skew.blocks['c']['s'] :])
                rt, rq=None, None
            if self.method == 'ccsdt':
                rd = self.skew.expand(b[:,0][span[0]:span[1]])
                rt = self.skew.expand(b[:,0][span[1]:])
                rq=None
            if self.method == 'ccsdtq':
                rd = self.skew.expand(b[:,0][span[0]:span[1]])
                rt = self.skew.expand(b[:,0][span[1]:span[2]])
                rq = self.skew.expand(b[:,0][span[2]:])

            hp = self.matvec(self.f, self.g, self.o, self.v,
                             ts=self.ts, td=self.td, tt=self.tt, tq=self.tq, rs=rs, rd=rd, rt=rt, rq=rq)
            stack = np.hstack((self.skew.reduce(hp[0]), self.skew.reduce(hp[1])))
            if 't' in self.method: stack = np.hstack((stack, self.skew.reduce(hp[2])))
            if 'q' in self.method: stack = np.hstack((stack, self.skew.reduce(hp[3])))

            s = stack.reshape(-1, 1)

            theta = 0.0

            converged = False

            for cycle in range(1, self.cycles):

                #last iteration energy
                post_theta = theta

                #solve projected subspace
                g = np.dot(b.T, s)
                theta, S = np.linalg.eig(g)

                #column with maximum overlap with initial guess
                idx = np.argsort(abs(S[0, :]))[-1]

                #get selected eigenpair
                S = np.real(S[:, idx])
                theta = np.real(theta[idx])

                # calculate residual vector
                w = np.dot(s, S)
                w -= theta * np.dot(b, S)

                #pre-condition
                ie = [np.reciprocal(self.d[0]), np.reciprocal(self.d[1]),
                      np.reciprocal(self.d[2]), np.reciprocal(self.d[3])]
                      
                if self.ion == 'ip': ie = [ie[0][0, :], ie[1][0,:,:,:],
                                           ie[2][0,:,:,:,:,:], ie[3][0,:,:,:,:,:,:,:]]
                if self.ion == 'ea': ie = [ie[0][:, 0], ie[1][:,:,0,:],
                                           ie[2][:,:,:,0,:,:], ie[3][:,:,:,:,0,:,:,:]]
               
                diagonal = np.hstack((self.skew.reduce(ie[0]), self.skew.reduce(ie[1])))
                if 't' in self.method: diagonal = np.hstack((diagonal, self.skew.reduce(ie[2])))
                if 'q' in self.method: diagonal = np.hstack((diagonal, self.skew.reduce(ie[3])))
                
                q = w/(theta - diagonal + 1e-30)

                #append new vector using Gram-Schmidt orthogonalisation
                for p in range(cycle):
                    v = b[:, p] * np.reciprocal(np.linalg.norm(b[:, p]))
                    q -= np.dot(v.T, q) * v
                q *= np.reciprocal(np.linalg.norm(q))

                delta = theta - post_theta

                if np.linalg.norm(w) < self.tol and abs(delta) < self.tol:
                    converged = True
                    break

                b = np.concatenate([b, q.reshape(b.shape[0], 1)], axis=1)

                rs   = self.skew.expand(b[:,cycle][:self.skew.blocks['c']['s'] ])
                if self.method in 'ccsd,ccsd(2)':
                    rd = self.skew.expand(b[:,cycle][self.skew.blocks['c']['s'] :])
                    rt=None
                if self.method == 'ccsdt':
                    rd = self.skew.expand(b[:,cycle][span[0]:span[1]])
                    rt = self.skew.expand(b[:,cycle][span[1]:])
                if self.method == 'ccsdtq':
                    rd = self.skew.expand(b[:,cycle][span[0]:span[1]])
                    rt = self.skew.expand(b[:,cycle][span[1]:span[2]])
                    rq = self.skew.expand(b[:,cycle][span[2]:])
                    
                hp = self.matvec(self.f, self.g, self.o, self.v,
                                       ts=self.ts, td=self.td, tt=self.tt, tq=self.tq, rs=rs, rd=rd, rt=rt, rq=rq)
                stack = np.hstack((self.skew.reduce(hp[0]), self.skew.reduce(hp[1])))
                if 't' in self.method: stack = np.hstack((stack, self.skew.reduce(hp[2])))
                if 'q' in self.method: stack = np.hstack((stack, self.skew.reduce(hp[3])))

                s = np.concatenate([s, stack.reshape(b.shape[0],1)], axis=1)
               
            if converged:
                values[k], vectors[:,k] = theta, np.dot(b, S)

                if self.ion == 'ee':
                    if self.method in 'ccsd,ccsd(2)':
                        rd = self.skew.expand(vectors[:,k][self.skew.blocks['c']['s']:])
                    if self.method in 'ccsdt,ccsdtq':
                        rd = self.skew.expand(vectors[:,k][span[0]:span[1]])
                    r0[k] = eom_ccsd_r0(self.f, self.g, self.o, self.v, ts=self.ts, td=self.td,
                               rs=self.skew.expand(vectors[:,k][:self.skew.blocks['c']['s']]),
                               rd=rd)/values[k]
            else:
                print('Failed to converge at ',theta)

        return values, vectors, r0

root_data = [{'ccsd': 18, 'ccsdt': 18, 'ccsdtq': [3]},
             {'ccsd': 10, 'ccsdt': 10, 'ccsdtq': 4},
             {'ccsd': 4, 'ccsdt': 4, 'ccsdtq': 4}]
if method[1] == 'ee': roots = root_data[0][method[0]]
if method[1] in ['ip']: roots = root_data[1][method[0]]
if method[1] in ['ea']: roots = root_data[2][method[0]]
eom = solver(method, mints, amplitude_file, roots=roots)

#global returns
values=eom.values
vectors=eom.vectors
block = eom.skew.blocks['c']['s']
roots = len(eom.root_list)
r0 = eom.r0
"""

if __name__ == '__main__':
    import sys
    sys.path.append('code_generation/')
    from codegen import eom
    import time
    import numpy as np
    
    def degeneracies(self, vector):
        #determine the degeneracies of a vector

        vector = vector[:]

        degeneracy_tuples = []
        while len(vector) != 0:

            #get the first element to test all other values against
            test = vector[0]

            #mark as True all matches and count True values
            matches = np.isclose(vector, test)
            counts = np.count_nonzero(matches == True)

            #remove all matches from vector
            idx = [n for n, i in enumerate(matches) if i]
            vector = np.delete(vector, idx)

            degeneracy_tuples.append((test, counts))

        return degeneracy_tuples

    print_file = True
    
    #===================================
    #       Define method here         =
    #===================================
    method, ion = 'ccsdtq', 'ip'        
    
    subs = eom(method.replace('(2)','2'), ion=ion, optimize='optimal')

    #read the produced code in code class variable python
    external_code = ''
    for source in subs.python.values():
        external_code += source + '\n\n'

    #define executable variables and exec'ute'
    data = {'mints': 'h2o.npz', 'method': [method, ion], 'amplitude_file': 'amplitudes.npz'}
    t = [time.time()]

    exec(external_code+internal_code,{},data)

    t += [time.time()]
    #elapsed time
    print('\nElapsed time is {: 5.3f} s'.format(t[1]-t[0]))

    #compare with reference energies
    if ion == 'ee':
        reference = {'ccsd':   [[0.382112, 3], [0.440682, 1], [0.480472, 3], [0.498623, 3], [0.535989, 1],
                                [0.568930, 3], [0.577851, 1], [0.675566, 3]],
                     'ccsdt':  [[0.383258, 3], [0.441718, 1], [0.480645, 3], [0.497689, 3], [0.535708, 1],
                                [0.567994, 3], [0.577483, 1], [0.674080, 3]],
                     'ccsdtq': [[0.441689, 1]],
                     'ccsd(2)':[[0.373178, 3], [0.431788, 1], [0.471675, 3], [0.490362, 3], [0.527806, 1],
                                [0.560630, 3], [0.565741, 1], [0.662627, 3]]}
    if ion == 'ip':
        reference = {'ccsd':   [[0.305156, 2], [0.391963, 2], [0.611036, 2], [1.200381, 2], [19.947903, 2]],
                     'ccsdt':  [[0.312970, 2], [0.397493, 2], [0.613455, 2], [1.170289, 2], [19.923765, 2]],
                     'ccsdtq': [[0.313679, 2], [0.397806, 2]]}
    if ion == 'ea':
        reference = {'ccsd':   [[0.58802493, 2], [0.72438646, 2]], 'ccsdt': [[0.58760622, 2], [0.72355276, 2]],
                     'ccsdtq': [[0.58755945, 2], [0.72347192, 2]]}

    #process the results for output
    values, vectors, r0 = data['values'], data['vectors'], data['r0']
    idx = np.argsort(values)
    
    roots = data['roots']
    values, vectors = values[idx][:roots], vectors[:, idx][:, :roots]


    print(' root     energy (au)    quasi-particle weight     r0        multiplicity\n', '-'*74)

    quasi_weights =  [np.linalg.norm(vectors[:, n][:data['block']])**2.0
                                       for n, x in enumerate(values)]
    j = 0
    for i, root in enumerate(degeneracies(None, values)):
        print(' {:2}      {:>10.6f}          {:>10.6f}      {:>10.6f}         {:2} '
                            .format(i, root[0].real, quasi_weights[j], r0[j], root[1]))
        j += root[1]
          
    #verify with reference data
    verified = True
    for i, root in enumerate(degeneracies(None, values)):
        verified = verified and np.isclose(root[0].real,reference[method][i][0]) and (root[1] == reference[method][i][1])
    print('\nverification is ', verified)

    #if you want a file of the external code
    if print_file: subs.code_file('eom_'+method+'_'+ion)
