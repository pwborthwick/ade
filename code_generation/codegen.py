from __future__ import division
from itertools import combinations, permutations, product

import numpy as np
import time
import re
import math
import sys
sys.path.append('../')
import ade

from permute import permute

'''
    class providing Python code for various methods listed in directory {type_levels}.
    called as either code('method') or as code('diagram reference').
    returns for 'method' a class variable {python} with keys for each level of cluster
    requested eg code('ccsd') with have a dictionary python with keys 'E'|'S'|'D'.
    returns for 'diagram reference a class variable python contianing runnable code
    for that diagram. There is an extra argument 'optimize' which defaults to 'none'
    but which can be set to 'optimal'|'greedy'|'einsum_path' reflecting the einsum
    options available from the numpy function.
'''

class code(object):

    def __init__(self, cluster_type='ccd', optimize='none'):
        
        type_levels = {'ccd':      [['D', 'E'], ['D', 'D']],
                       'ccsd':     [['SD', 'E'], ['SD', 'S'], ['SD', 'D']],
                       'ccsdt':    [['SDT','E'], ['SDT', 'S'], ['SDT', 'D'], ['SDT', 'T']],
                       'ccsdtq':   [['SDTQ','E'], ['SDTQ', 'S'], ['SDTQ', 'D'], ['SDTQ', 'T'], ['SDTQ', 'Q']],
                       'ccsdt-1a': [['SDT','E'], ['SDT', 'S']], 'ccsdt-1b': [['SDT','E'], ['SDT', 'S']],
                       'ccsdt-2':  [['SDT','E'], ['SDT', 'S']],
                       'lccd':     [['1+T_2', 'E'], ['1+T_2', 'D']],
                       'lccsd':    [['1+T_1+T_2', 'E'], ['1+T_1+T_2', 'S'],['1+T_1+T_2', 'D']],
                       'cc3':      [['SDT', 'E'], ['SDT', 'S'], ['SDT', 'D']],
                       'qcisd':    [['1+T_2', 'E'], ['T_1+T_2+T_1 T_2','S'], ['1+T_1+T_2+\frac{1}{2} T_2 T_2', 'D']],
                       'ccsd(t)':  [['SD', 'E'], ['SD', 'S'], ['SD', 'D']]}

        #intercept a diagram request
        if '_' in cluster_type:
            self.python = self.code_diagram(cluster_type)
            return
        
        self.type = cluster_type
        self.levels = type_levels[cluster_type]
        self.python = {}

        self.optimize = optimize
        if self.optimize == 'einsum_path':
            self.load_einsum_data()
            
        for level in self.levels:
            self.level = level[1]
            self.ade = ade.expansion(level[0], level[1]) if '+' not in level[0] else ade.expansion(order=level[1], series=level[0])
            self.ade.order_by_reference()

            if level[1] == 'E': self.python['E'] = self.code_energy()
            else: self.python[level[1]] = self.code_amplitudes()

        if self.type == 'cc3': self.custom_diagrams()
        if self.type in ['ccsdt-1a','ccsdt-1b','ccsdt-2']: self.approximate_triples()
        if self.type == 'ccsd(t)': self.perturbative_triples()
        
    def load_einsum_data(self):
        #load file with predetermined einsum paths

        self.einsum_data, einsum_file = {}, 'einsum_path.txt'

        with open(einsum_file, 'r') as f:
            for line in f:
                if line[0] == ':': continue
                einsum_list = line.rstrip('\n').split('&')
                self.einsum_data[einsum_list[0].strip()] = einsum_list[1:][0]

    def approximate_triples(self):
        #ccsdt-1a

        diagrams = []

        self.level = 'D'
        order = 'SD' if self.type == 'ccsdt-1a' else 'SDT'
        
        self.ade = ade.expansion(order, self.level)
        self.ade.order_by_reference

        if self.type == 'ccsdt-1a':
            self.ade.ade += ade.expansion(order='D', series='T_3').ade
        
        self.python[self.level] = self.code_amplitudes()

        self.level = 'T'
        self.ade = ade.expansion('SDT', 'T')
        self.ade.order_by_reference()

        for diagram in self.ade.ade:
            if diagram['reference'] in ['T_{1a}','T_{1b}','T_{2a}','T_{2b}']: diagrams.append(diagram)
            if self.type in ['ccsdt-2']:
                if diagram['reference'] in ['T_{3a}','T_{3b}','T_{3c}','T_{3d}','T_{3e}']: diagrams.append(diagram)
                
        self.ade.ade = diagrams
        self.python[self.level] = self.code_amplitudes()
        
    def custom_diagrams(self):
        #cc3 type methods

        diagrams = []

        self.level = 'T'
        self.ade = ade.expansion(order='T', series='T_1 T_2 + \frac{1}{2} T_1 T_1 T_2+\frac{1}{6} T_1 T_1 T_1 T_2 + T_2')
        self.ade.order_by_reference        

        for diagram in self.ade.ade:
            diagrams.append(diagram)

        self.ade = ade.expansion(order='T', series='T_3 +\frac{1}{2} T_2 T_2 + T_1 T_3')
        self.ade.order_by_reference

        for diagram in self.ade.ade:
            if not diagram['id'][diagram['id'].index('(')+1:diagram['id'].index(')')] in 'pp,hh,hp,ph': continue
            diagrams.append(diagram)

        self.ade.ade = diagrams
        self.python[self.level] = self.code_amplitudes()
        
    def code_energy(self):
        #code a Python subroutine for energy computation

        sign, tab = ' = ', '    '
        
        #header
        code  = 'def cc_e(fs, gs, o, v, ts=None, td=None, tt=None, tq=None):\n'
        code += '\n' + tab + "'''\n" + tab + 'ADE generated level [E] on ' + time.strftime('%d %b %Y')
        code += '\n' + tab + 'for coupled-cluster method ' + self.type
        code += '\n' + tab + "'''"'\n\n' + tab + 'from numpy import einsum\n'

        #loop over diagrams
        for diagram in self.ade.ade:

            #comment line
            code += '\n' + tab + '# ' + diagram['formula'] 

            #primary code line
            assignment = 'E ' + sign
            code += '\n' + tab + assignment + diagram['code'].replace('np.','')

            sign = '+= '             
            code += '\n'

        #return line
        code += '\n' + tab + 'return E'

        return code

    def format_line(self, line, cut_at):
        #slice permutation line into maximum 'cut_at' lengths

        #find all the einsums
        positions = [m.start() for m in re.finditer('einsum', line)]+[len(line)]
        sliced, tab = '', ''
        
        #loop until no einsums remain
        while (line != ''):
            if len(line) <= cut_at+1:
                sliced += tab+line + '\n'
                break

            i = next((x for x, val in enumerate(positions) if val >= cut_at),0)-1
            length = positions[i]
            sliced += tab+line[:positions[i]] +'\n'

            #re-adjust line and einsum positions for next slice
            line = line[positions[i]:]
            positions = [j-length for j in positions[i+1:]]

            tab = '         '

        return sliced.replace('+= ','+= (')[:-1]+')'

    def code_amplitudes(self):
        #code a Python subroutine for amplitudes
        
        amplitude, sign, tab = 'T' , '+= ', '    '

        #header
        code  = 'def cc_' + self.level.lower() + '(fs, gs, o, v, ts=None, td=None, tt=None, tq=None):\n'
        code += '\n' + tab + "'''\n" + tab + 'ADE generated level [' + self.level + '] on ' + time.strftime('%d %b %Y') + '\n'
        code += tab + 'for coupled-cluster method ' + self.type + '\n' + tab + "'''"
        code += '\n\n' + tab + 'from numpy import einsum, zeros_like\n'

        code += tab + 'T = zeros_like(t' + self.level.lower() + ')\n'
        
        #initialise permutation class
        iterate = permute(self.level)
        
        #loop over diagrams
        for diagram in self.ade.ade:

            #comment line
            code += ('\n' + tab + '# ' + diagram['formula'] + '\t\t' +
                                         diagram['reference'] + '\t' + diagram['algorithm'])

            do_permutation = (diagram['permutation'] != '')
            primary_t = 't ' if do_permutation else 'T '

            #if optimize == einsum_path get path from file
            einsum_path = {'none': ')', 'optimal': ", optimize = 'optimal')", 'greedy': ", optimize = 'greedy')",
                           'einsum_path': ')'}[self.optimize]
                           
            if self.optimize == 'einsum_path':
                is_optimized = self.einsum_data.get(diagram['reference'])
                if is_optimized != None:                   
                    einsum_path = ', optimize = einsum_path)'
                    code += '\n' + tab + 'einsum_path = ' + is_optimized
             
            #primary code line
            assignment = primary_t + sign if not do_permutation else primary_t + ' = '
            code += '\n' + tab + assignment + diagram['code'].replace('np.','').replace(')', einsum_path)

            #permutation transpose line
            if do_permutation:
                iterate.do_encode(diagram['permutation'])
                permutation_code = '\n' + tab + iterate.decode_term(diagram)
                code += self.format_line(permutation_code, 90)
                
            code += '\n'
            sign = ' += '

        #return line
        code += '\n' + tab + 'return T'

        return code
        
    def code_file(self, file):
        #generate a file of all subroutines

        with open(file+'.ade', 'w', encoding="utf-8") as f:
            for fn in self.python.keys():

                f.writelines(self.python[fn])
                f.write('\n\n')


    def code_diagram(self, user_diagram, no_tab = True):
        #code a specific diagram

        level = user_diagram[0]
        self.ade = ade.expansion('SDTQ', level)

        tab = '    ' if not no_tab else ''
        sign = '= '
        
        #initialise permutation class
        iterate = permute(level)

        code = 'T = 0.0'
        for diagram in self.ade.ade:

            if diagram['reference'] == user_diagram:

                code += '\n' + tab + '# ' + diagram['formula']
                
                do_permutation = (diagram['permutation'] != '')
                primary_t = 't ' if do_permutation else 'T '
            
                #primary code line
                assignment = primary_t + sign if not do_permutation else primary_t + ' = '
                code += '\n' + tab + assignment + diagram['code'].replace('np.','')

                #permutation swapaxes line
                sign = '+='
                if do_permutation:
                    iterate.do_encode(diagram['permutation'])
                    permutation_code = '\n' + tab + iterate.decode_term(diagram)
                    code += self.format_line(permutation_code, 90)
        
                code += '\n'

                break

        return code

    def perturbative_triples(self):
        #code for CCSD(t)
        
        from ade import diagrams
        import time

        #initialise permutation class
        iterate = permute('T')

        #construct diagram directory T1a, T1b and disconnected custom diagram
        self.ade = ade.expansion(order='T', series='T_2')
        self.ade.ade.append(diagrams.custom_disconnected_diagram())

        sign, tab = ' = ', '    '

        #subroutine header
        code  = 'def perturbative_triples(fs, gs, o, v, d, ts=None, td=None, tt=None, tq=None):'
        code += '\n\n' + tab + "'''\n" + tab + 'ADE generated level [' + 'SD' + '] on ' + time.strftime('%d %b %Y') + '\n'
        code += tab + 'for coupled-cluster method Tt\n' + tab + "'''"
        code += '\n\n' + tab + 'from numpy import einsum\n'

        #loop of diagrams in dictionary
        for i, diagram in enumerate(self.ade.ade):

            if i != 1: code += '\n' + tab + 'T  = 0'

            #comment line
            code += ('\n' + tab + '# ' + diagram['formula'] + '\t\t' +
                                         diagram['reference'] + '\t' + diagram['algorithm'])

            #primary code line
            assignment = 't  = ' 
            code += '\n' + tab + assignment + diagram['code'].replace('np.','') 

            #permutation swapaxes line
            do_permutation = (diagram['permutation'] != '')
            if do_permutation:
                iterate.do_encode(diagram['permutation'])
                permutation_code = '\n' + tab + iterate.decode_term(diagram)
                code += self.format_line(permutation_code, 90)

                code += '\n' + tab + 't_connected = T.copy()' if i == 1 else ''
                            
            code += '\n'

        code += '\n' + tab + 't_disconnected = T\n'
        code += '\n' + tab + 'triples = (t_connected + t_disconnected) * d'
        code += '\n' + tab + "perturbation_energy = einsum('abcijk, abcijk ->', t_connected, triples, optimize='optimum')/36.0"
        code += '\n\n' + tab + 'return perturbation_energy'

        #append subroutine to python['D']
        self.python['D'] += '\n\n' + code

'''
    class providing Python code for eom methods listed in directory {type_levels}.
    called as either code('method') or as code('diagram reference').
    returns for 'method' a class variable {python} with keys for each block of
    the Hamiltonian. There is an extra argument 'optimize' which defaults to 'none'
    but which can be set to 'optimal'|'greedy' reflecting the einsum options available
    from the numpy function. Optionally the argument 'ion' can be set as '+' for ip and
    '-' for ea, The method 'code_file(file)name) will write the code to the file.
'''

class eom(object):

    def __init__(self, eom_type='ccsd', ion='ee', optimize='none'):
        
        type_levels = {'ccsd':     [['SD', 'E'], ['SD', 'S'], ['SD', 'D']],
                       'ccsdt':    [['SDT','E'], ['SDT','S'], ['SDT','D'], ['SDT', 'T']],
                       'ccsdtq':   [['SDTQ', 'E'], ['SDTQ','S'], ['SDTQ','D'], ['SDTQ', 'T'], ['SDTQ', 'Q']],
                       'ccsd2':    [['E', '1 + T_2'], ['S', '1 + T_2'], ['D', '1 + T_2']]}

        #intercept a diagram request
        if '_' in eom_type:
            self.python = self.code_diagram(eom_type)
            return
        
        self.type = eom_type
        level = type_levels[eom_type]
        self.python = {}

        self.optimize = optimize

        self.ade = []
        for t in type_levels[eom_type]:
            a = (ade.expansion(t[0], t[1], eom=ion) if not self.type == 'ccsd2'
                else ade.expansion(order=t[0], series=t[1], eom=ion))
            
            a.order_by_reference()
            self.ade.append(a.ade)

        self.python[level[0][0]] = self.eom_ccsd(ion)

    def format_line(self, line, cut_at):
        #slice permutation line into maximum 'cut_at' lengths

        #find all the einsums
        positions = [m.start() for m in re.finditer('einsum', line)]+[len(line)]
        sliced, tab = '', ''
        
        #loop until no einsums remain
        while (line != ''):
            if len(line) <= cut_at+1:
                sliced += tab+line + '\n'
                break

            i = next((x for x, val in enumerate(positions) if val >= cut_at),0)-1
            length = positions[i]
            sliced += tab+line[:positions[i]] +'\n'

            #re-adjust line and einsum positions for next slice
            line = line[positions[i]:]
            positions = [j-length for j in positions[i+1:]]

            tab = '         '

        return sliced.replace('+= ','+= (')[:-1]+')'
    
    def code_file(self, file):
        #generate a file of all subroutines

        with open(file, 'w', encoding="utf-8") as f:
            for fn in self.python.keys():

                f.writelines(self.python[fn])
                f.write('\n\n')

        
    def eom_ccsd(self, ion):
        #convert 'r' form to block form
        
        tab = '    '
        
        level = '[1h-1p, 2h-2p]'
        if self.type == 'ccsdt' : level = '[1h-1p, 2h-2p, 3h-3p]'
        if self.type == 'ccsdtq': level = '[1h-1p, 2h-2p, 3h-3p, 4h-4p]'
        if ion == 'ip':
            level = level.replace('-1p','').replace('2p','1p').replace('3p','2p').replace('4p','3p')
        if ion == 'ea':
            level = level.replace('1h-','').replace('2h','1h').replace('3h','2h').replace('4h','3h')
                
        #globals
        code = 'global eom_' + self.type+'_'+ion+', eom_ccsd_r0\n\n'
        #header
        code += 'def eom_' + self.type +'_'+ion+'(fs, gs, o, v, ts=None, td=None, tt=None, tq=None, \n'
        code += '                              rs=None, rd=None, rt=None, rq=None):\n'
        code += '\n' + tab + "'''\n" + tab + 'ADE generated level '+level+' on ' + time.strftime('%d %b %Y') + '\n'
        code += tab + 'for eom method ' + self.type + '\n' + tab + "'''"
        code += '\n\n' + tab + 'from numpy import einsum, zeros_like\n'

        R = 'R = [None, None]'
        if 't' in self.type: R = R.replace(']', ', None]')
        if 'q' in self.type: R = R.replace(']', ', None]')
        
        code += '\n' + tab + R

        permutations = [{'':''}, {'':''}]
        if 't' in self.type: permutations.append({'':''})
        if 'q' in self.type: permutations.append({'':''})
        
        block_header = '# 1h-1p Hamiltonian block|# 2h-2p Hamiltonian block|# 3h-3p Hamiltonian block|# 4h-4p Hamiltonian block'
        if ion == 'ip':
            block_header = (block_header.replace('-1p','').replace('2p','1p').replace('3p','2p').replace('4p','3p'))
        if ion == 'ea':
            block_header = (block_header.replace('1h-','').replace('2h','1h').replace('3h','2h').replace('4h','3h'))
        block_header = block_header.split('|')
        
        #loop over diagrams
        for i, block in enumerate(self.ade[1:]):

            sign = '  += '
            primary_t = 't'
            
            #initialise permutation class
            iterate = permute(['S', 'D', 'T', 'Q'][i])

            for diagram in block:

                permutation = diagram['permutation'].strip()
                if not permutation in permutations[i].keys(): permutations[i][permutation] = ''

                #if optimize == einsum_path get path from file
                einsum_path = {'none': ')', 'optimal': ", optimize = 'optimal')", 'greedy': ", optimize = 'greedy')"}[self.optimize]
                           
                #primary code line
                assignment = primary_t + sign
                permutations[i][permutation] += '\n' + tab + assignment + diagram['code'].replace('np.','').replace(')', einsum_path)

        for n, block in enumerate(permutations):
            code += '\n\n' + tab + block_header[n]

            code += '\n\n' + tab + 'R['+str(n)+'] = zeros_like('+['rs','rd','rt','rq'][n]+')'

            for i, p in enumerate(block.keys()):
                code += ''.join([x for x in block[p]]).replace('+=',' =',1)

                r = 'R['+str(n)+']'

                do_permutation = (p != '')
                if do_permutation:

                    iterate = permute(['S', 'D', 'T', 'Q'][n])
                    iterate.do_encode(p)

                    trans = self.format_line('\n' + tab + iterate.decode_term('', left=r), 90) + '\n'

                    #adjust for ionisation tensor shapes
                    if ion == 'ip':
                        trans = trans.replace('abcd'[(n)],'')
                    if ion == 'ea':
                        trans = trans.replace('ijkl'[(n)],'')

                    code += trans
                else:
                    if block[p].strip() != '': code += '\n'+tab+r+' += t\n'
                
        code += '\n\n' + tab + 'return R'

        #for IP and EA no R zero
        if self.ade[0] != []:
            #do the r-zero subroutine
            code += '\n\ndef eom_ccsd_r0(fs, gs, o, v, ts=None, td=None, rs=None, rd=None):\n'
            code += '\n' + tab + "'''\n" + tab + 'ADE generated level [E] on ' + time.strftime('%d %b %Y') + '\n'
            code += tab + 'for eom method ' + self.type + '\n' + tab + "'''"
            code += '\n\n' + tab + 'from numpy import einsum\n'

            assignment = 'E  = '
            for diagram in self.ade[0]:
                code += '\n' + tab + '#' + diagram['formula']
                code += '\n' + tab + assignment + diagram['code'].replace('np.','').replace(')', einsum_path)
                assignment = 'E += '

            code += '\n\n' + tab + 'return E'

        return code

'''
    class providing Python code for double ionisation eom methods listed in 
    directory {type_levels}. Called as either code('method') or as code('diagram
    reference'). returns for 'method' a class variable {python} with keys for each block 
    of the Hamiltonian. There is an extra argument 'optimize' which defaults to 'none'
    but which can be set to 'optimal'|'greedy' reflecting the einsum options available
    from the numpy function. Optionally the argument 'ion' can be set as '+' for ip and
    '-' for ea, The method 'code_file(file)name) will write the code to the file.
'''

class di_eom(object):

    def __init__(self, eom_type='ccsd', ion='ip', optimize='none'):
        
        type_levels = {'ccsd':      [['SDT', '1 + T_1 + \frac{1}{2} T_1 T_1 + T_1 T_2 + T_2' ], ['D', 'T']],
                       'ccsd(+)':   [['SDTQ', '1 + T_1 + \frac{1}{2} T_1 T_1 + T_1 T_2 + T_2' ], ['D', 'T', 'Q']],
                       'ccsdt(-)':  [['SDTQ', '1 + T_1 + \frac{1}{2} T_1 T_1 + T_1 T_2 + T_2 + T_3' ], ['D', 'T']],
                       'ccsdt(+L)': [['SDTQ', '1 + T_1 + \frac{1}{2} T_1 T_1 + T_1 T_2 + T_2 + T_3' ], ['D', 'T', 'Q']],
                       'ccsdt(+)':  [['SDTQ', '1 + T_1 + \frac{1}{2} T_1 T_1 + T_1 T_2 + T_2 + T_3 +' +
                                              ' \frac{1}{2} T_2 T_2 + \frac{1}{2} T_1 T_1 T_2 + T_1 T_3'], ['D', 'T', 'Q']]}
        
        #intercept a diagram request
        if '_' in eom_type:
            self.python = self.code_diagram(eom_type)
            return
        
        level = type_levels[eom_type][0]
        self.python = {}

        self.optimize = optimize

        self.ade = []
        for t in type_levels[eom_type][1]:
            a = ade.expansion(order=t, level=level[0], series=level[1], eom='ee')
            for block in range(2):
                io = ade.ionisation(ion, a).method()
                a.ade = io[:]
            a.order_by_reference()
            self.ade.append(a.ade)
            
        #rename
        block_type = ['(3h-1p)', '(4h-2p)'] if ion == 'ip' else ['(1h-3p)', '(2h-4p)']
        self.type = {'ccsd':'ccsd', 'ccsd(+)':'ccsd'+block_type[1], 'ccsdt(-)':'ccsdt'+block_type[0],
                    'ccsdt(+L)':'ccsdt'+block_type[1], 'ccsdt(+)':'ccsdt'+block_type[1]}[eom_type]

        self.python[eom_type[2:].upper()] = self.eom_ccsd(ion)

    def format_line(self, line, cut_at):
        #slice permutation line into maximum 'cut_at' lengths

        #find all the einsums
        positions = [m.start() for m in re.finditer('einsum', line)]+[len(line)]
        sliced, tab = '', ''
        
        #loop until no einsums remain
        while (line != ''):
            if len(line) <= cut_at+1:
                sliced += tab+line + '\n'
                break

            i = next((x for x, val in enumerate(positions) if val >= cut_at),0)-1
            length = positions[i]
            sliced += tab+line[:positions[i]] +'\n'

            #re-adjust line and einsum positions for next slice
            line = line[positions[i]:]
            positions = [j-length for j in positions[i+1:]]

            tab = '         '

        return sliced.replace('+= ','+= (')[:-1]+')'
    
    def code_file(self, file):
        #generate a file of all subroutines

        with open(file, 'w', encoding="utf-8") as f:
            for fn in self.python.keys():

                f.writelines(self.python[fn])
                f.write('\n\n')

    def eom_ccsd(self, ion):
        #convert 'r' form to block form
        
        tab = '    '
        
        level = '[2h-2p, 3h-3p, 4h-4p]'
        if ion == 'ip': level = level.replace('-2p','').replace('3p','1p').replace('4p','2p')
        if ion == 'ea': level = level.replace('2h-','').replace('3h','1h').replace('4h','2h')
        if not '(4h-2p)' in self.type: level = level.replace(', 4h-2p','').replace(', 2h-4p','')
        
        code = 'global eom_' + self.type+'_d'+ion+'\n\n'
        
        #header
        code += 'def eom_' + self.type +'_d'+ion+'(fs, gs, o, v, ts=None, td=None, tt=None, tq=None, \n'
        code += '                              rs=None, rd=None, rt=None, rq=None):\n'
        code += '\n' + tab + "'''\n" + tab + 'ADE generated level '+level+' on ' + time.strftime('%d %b %Y') + '\n'
        code += tab + 'for eom method ' + self.type + '\n' + tab + "'''"
        code += '\n\n' + tab + 'from numpy import einsum, zeros_like\n'

        R = 'R = [None, None]'
        if ('(4h-2p)' in self.type): R = R.replace(']', ', None]')
        if ('(2h-4p)' in self.type): R = R.replace(']', ', None]')

        code += '\n' + tab + R

        permutations = [{'':''}, {'':''}]
        if ('(4h-2p)' in self.type): permutations.append({'':''})
        if ('(2h-4p)' in self.type): permutations.append({'':''})

        block_header = '# 2h-2p Hamiltonian block|# 3h-3p Hamiltonian block|# 4h-4p Hamiltonian block'
        if ion == 'ip':
            block_header = (block_header.replace('-2p','').replace('3p','1p').replace('4p','2p'))
        if ion == 'ea':
            block_header = (block_header.replace('2h-','').replace('3h','1h').replace('4h','2h'))
        block_header = block_header.split('|')

        #loop over diagrams
        for i, block in enumerate(self.ade):

            sign = '  += '
            primary_t = 't'
            
            #initialise permutation class
            iterate = permute(['S', 'D', 'T', 'Q'][i])

            for diagram in block:

                permutation = diagram['permutation'].strip()
                if not permutation in permutations[i].keys(): permutations[i][permutation] = ''

                #if optimize == einsum_path get path from file
                einsum_path = {'none': ')', 'optimal': ", optimize = 'optimal')", 'greedy': ", optimize = 'greedy')"}[self.optimize]
                           
                #primary code line
                assignment = primary_t + sign
                permutations[i][permutation] += '\n' + tab + assignment + diagram['code'].replace('np.','').replace(')', einsum_path)

        for n, block in enumerate(permutations):
            code += '\n\n' + tab + block_header[n]

            code += '\n\n' + tab + 'R['+str(n)+'] = zeros_like('+['rs','rd','rt','rq'][n]+')'

            for i, p in enumerate(block.keys()):
                code += ''.join([x for x in block[p]]).replace('+=',' =',1)

                r = 'R['+str(n)+']'

                do_permutation = (p != '')
                if do_permutation:

                    iterate = permute(['D', 'T', 'Q'][n])
                    iterate.do_encode(p)

                    trans = self.format_line('\n' + tab + iterate.decode_term('', left=r), 90) + '\n'

                    #adjust for ionisation tensor shapes
                    if ion == 'ip':
                        trans = trans.replace('abcd'[:(2+n)][-2:],'')
                    if ion == 'ea':
                        trans = trans.replace('ijkl'[:(2+n)][-2:],'')

                    code += trans
                else:
                    if block[p].strip() != '': code += '\n'+tab+r+' += t\n'

        code += '\n\n' + tab + 'return R'

        return code

'''
    Class providing restructuring of anti-symmetic tensors. an n x n anti-symmetric tensor contains
    only n(n-1)/2 unique elements rather than n*n. This class reduces and expands such a tensor
    for efficient storage in Davidson inerative solvers. There is also a class method antisymmetrize_by_subspaces
    which can anti-symmetrise a tensor useful for creating test amplitudes.
'''

class anti_symmetric(object):

    def __init__(self, o, v, ion='ee'):

        from math import comb

        self.o, self.v = o, v

        if ion == 'ee':
            self.blocks = {'p':{'s': None, 'd': [(0,1),(2,3)], 't': [(0,1,2),(3,4,5)],
              'q': [(0,1,2,3),(4,5,6,7)]}, 's': {'s':(v,o), 'd':(v,v,o,o), 't':(v,v,v,o,o,o),
              'q':(v,v,v,v,o,o,o,o)}, 'c': {'s':(v*o), 'd': (comb(v,2)*comb(o,2)),
              't':(comb(v,3)*comb(o,3)), 'q':(comb(v,4)*comb(o,4))}, 'e':{'s':(o,v),
              'd':(comb(v,2),comb(o,2)), 't':(comb(v,3),comb(o,3)), 'q':(comb(v,4),comb(o,4))}}
        elif ion == 'ip':
            self.blocks = {'p':{'s': None, 'd': [(0,),(1,2)], 't': [(0,1),(2,3,4)], 'q':[(0,1,2),(3,4,5,6)]}, 'c': {'s':(o),
                           'd':(v*comb(o,2)), 't': (comb(v,2)*comb(o,3)), 'q': (comb(v,3)*comb(o,4))}, 'e': {'s':(o),
                           'd':(v, comb(o,2)), 't':(comb(v,2),comb(o,3)), 'q': (comb(v,3),comb(o,4))}, 's':{'s':(o,),
                           'd':(v,o,o), 't':(v,v,o,o,o), 'q':(v,v,v,o,o,o,o)}}
        elif ion == 'ea':
            self.blocks = {'p':{'s': None, 'd': [(0,1),(2,)], 't': [(0,1,2),(3,4,)], 'q': [(0,1,2,3),(4,5,6,)]}, 'c': {'s':(v),
                                'd':(comb(v,2)*o), 't':(comb(v,3)*comb(o,2)), 'q':(comb(v,4)*comb(o,3))}, 'e': {'s':(v),
                                'd':(comb(v,2),o),'t':(comb(v,3),comb(o,2)), 'q':(comb(v,4),comb(o,3))}, 's':{'s':(v,),
                                'd':(v,v,o), 't':(v,v,v,o,o), 'q':(v,v,v,v,o,o,o)}}
                       
    def canonical_indices(self, n, k):
        return np.array(list(combinations(range(n), k)))

    def parity(self, p):
        #calculates the parity of a permutation tuple (+1 for even, -1 for odd)
        
        inversions = sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j])
        return 1 if inversions % 2 == 0 else -1

    def all_permutations(self, k):
        
        permutation = list(permutations(range(k)))
        signs = [self.parity(p) for p in permutation]
        
        return permutation, signs

    def reduce(self, tensor):

        order = {'1':'s', '2':'s', '3':'d','4':'d','5':'t','6':'t','7':'q','8':'q'}[str(tensor.ndim)]
        blocks = self.blocks['p'][order]

        if blocks == None:
            return tensor.reshape(-1)

        canonical = [self.canonical_indices(self.blocks['s'][order][block[0]], len(block)) for block in blocks]
        flat = np.zeros(tuple(len(c) for c in canonical), dtype=tensor.dtype)

        for p in product(* [range(len(c)) for c in canonical]):
            idx = [None]*tensor.ndim

            for i, (c, block) in enumerate(zip(canonical, blocks)):
                for ax, value in zip(block, c[p[i]]):
                    idx[ax] = value

            flat[p] = tensor[tuple(idx)]
        
        return flat.reshape(-1)


    def expand(self, vector):

        extent = vector.shape[0]
        for k,x in zip(self.blocks['c'].keys(),self.blocks['c'].values()):
            if extent == x: break
        order = k
        
        if self.blocks['p'][order] == None:
            return vector.reshape(self.blocks['s'][order])
        
        tensor = np.zeros(self.blocks['s'][order], dtype=vector.dtype)
        vector = vector.reshape(self.blocks['e'][order])

        # precompute permutations for each block
        permutation = [self.all_permutations(len(block)) for block in self.blocks['p'][order]]
        shape = self.blocks['s'][order]
        canonical = [self.canonical_indices(shape[block[0]], len(block)) for block in self.blocks['p'][order]]

        for x in product(*[range(len(c)) for c in canonical]):

            # loop over all permutation combinations
            for selected_p in product(*[range(len(p[0])) for p in permutation]):
                sign = 1
                idx = [None]*len(shape)

                for i, (pc, c, block) in enumerate(zip(selected_p, canonical, self.blocks['p'][order])):
                    sign *= permutation[i][1][pc]
                    for ax, pos in zip(block, permutation[i][0][pc]):
                        idx[ax] = c[x[i]][pos]

                tensor[tuple(idx)] = sign * vector[x]

        return tensor
    
    def antisymmetrize_by_subspaces(self, tensor):
        '''
        Automatically groups matching dimensions of a tensor and anti-symmetrises 
        within those specific blocks. Safe for mixed dimensions.
        '''
        
        tensor = np.asarray(tensor, dtype=float)
        
        #Group axes indices by their dimension sizes
        groups = {}
        for axis, size in enumerate(tensor.shape):
            groups.setdefault(size, []).append(axis)

        transform = np.copy(tensor)
        
        #apply anti-symmetrisation to each group of matching dimensions independently
        for size, axes in groups.items():

            tdim = len(axes)
            
            #cannot anti-symmetrise singletons
            if tdim < 2: continue
                
            #create a workspace accumulator for this specific dimension group
            subspace = np.zeros_like(transform)
            
            #generate all permutations internal to this group of axes
            for p in permutations(range(tdim)):
                sign = self.parity(p)
                
                #map the local permutation back to the actual tensor axes layout
                map = list(range(tensor.ndim))
                for i, target in enumerate(p):
                    map[axes[i]] = axes[target]
                    
                #accumulate the transposed version with its parity sign
                subspace += sign * np.transpose(transform, map)
                
                
            #average out by the factorial of permutations for this sub-block
            transform = subspace / math.factorial(tdim)
            
        return transform

'''
    DIIS class to provide accelerated convergence in amplitude computations.
'''
class DIIS(object):

    def __init__(self, filter, capacity, amplitudes):

        self.filter = filter
        self.buffer = [self.compress(amplitudes)]
        self.errors = []
        self.cache  = []
        self.size   = 0
        self.capacity = capacity

    def compress(self, amplitudes):
        #remove None values

        return [amplitudes[i] for i in self.filter]

    def expand(self, amplitudes):
        #pad None values back into list

        application = 4
        expand_set = [None] * application
        for i, x in enumerate(self.filter):
            expand_set[x] = amplitudes[i]

        return expand_set

    def add(self, amplitudes):
        #store current amplitude prior to update

        self.cache = self.compress(amplitudes)

    def build(self, amplitudes):
        #build the new amplitudes
    
        amplitudes = self.compress(amplitudes)
        
        self.buffer.append([i.copy() for i in amplitudes])
        self.order = len(amplitudes)
        
        error = [(self.buffer[-1][i] - self.cache[i]).ravel() for i in range(self.order)]
        self.errors.append(np.concatenate(error))

        if (len(self.buffer) > self.capacity):
            del self.buffer[0]
            del self.errors[0]
        self.size = len(self.buffer) - 1

        #construct b-matrix
        n = self.size
        b = np.zeros((self.size+1,self.size+1))
        for i in range(0, self.size):
            for j in range(0, i+1):
                b[j,i] = np.dot(self.errors[i], self.errors[j])
                b[i,j] = b[j,i]
        for i in range(0, n):
            b[self.size, i] = -1
            b[i, self.size] = -1

        # Build residual vector
        residual = np.zeros(self.size + 1)
        residual[-1] = -1

        # Solve Pulay equations for weights
        try:
            weights = np.linalg.solve(b, residual)
        except np.linalg.LinAlgError as e:
            if 'Singular matrix' in str(e): exit('diis failed with singular matrix')

        # Calculate new amplitudes
        amplitudes = [amplitudes[i]*0.0 for i in range(self.order)]
        for n in range(self.size):
            for i in range(self.order): amplitudes[i] += weights[n] * self.buffer[n + 1][i]

        return self.expand(amplitudes)

eom('ccsdtq', 'ea', optimize='optimal')
