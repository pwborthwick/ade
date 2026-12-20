from __future__ import division
from sympy import *
from sympy.polys.ring_series import rs_exp
from itertools import permutations
import re
import lablib
import ast

from code_generation import permute
'''
    Basis class for ADE, from order of diagrams and the level it determines the valid
    connected diagrams and determines the sign, factor, permutations and labeling.
    Class variable ade [{}] is a list of dictionaries, one entry for each diagram.
    Class method .order_by_reference() will order list of diagrams according to
    Shavitt & Bartlett referencing.
    Dictionary keys are:
     {id:labels:algorithm:sign:factor:sigma:permutation:latex:code:formula:reference:contraction}

    For custom series the terms should be separated by a '+' and the amplitudes within a term
    separated by a space. eg '1 + T_1 T_1'
'''
class expansion(object):
    #exponential expansion of amplitude operators

    def __init__(self, level='', order='', series='', eom= ''):
        #class initiator 
        #- level (str) the operator types to include 'SD' will include T_1 and T_2
        #- order (int) the maximium degree of powers of operators to include
        #- coupled-cluster method CCD
        #- series an amplitude operator series eg 1 + T_1 + \frac{1}{2} T_2 T_2

        self.vertex = {
        'pp': ['+'], 'hh':['-'],'ph':['0'], 'hp':['+', '-'],
        'hhhh':['+', '+'], 'pppp':['-', '-'],'phph':['+', '-'], 'ppph':['+'], 'phpp':['+', '+', '-'],
        'hphh':['-'], 'hhhp':['+', '-', '-'], 'pphh':['0'], 'hhpp':['+', '+', '-', '-']
        }

        self.interaction = {
        'pp':[0],'hh':[0],'ph':[+1],'hp':[-1],'hhhh':[0],'pppp':[0],'phph':[0],'ppph':[+1],
        'phpp':[-1],'hphh':[+1],'hhhp':[-1],'pphh':[+2],'hhpp':[-2]
        }

        self.eom_type = eom
        self.eom = (eom in ['ee','ip','ea'])

        #must be either expansion or individual contraction
        assert ((level + order) != '') or (series != '')

        if (level + order) != '' and series == '':
            self.level = level ; self.order = {'E':2, 'S':3, 'D':4, 'T':5, 'Q':6}[order]
            
            #reduce order for eom as r amplitude adds 1
            if self.eom: self.order -= 1
            
            
            #get the operator set and 
            self.construct()

            #reduce to required order
            self.to_cluster_order()

            #add vertex to operator definition
            self.operator_vertex()

            #make a dictionary of diagram types
            self.diagram_dictionary(order)
            
        if series != '':
            self.custom_series(order, series)

        self.diagram_class = diagrams(self)
        self.ade = self.diagram_class.allocate_labels()

        #if coupled-cluster or eom-ee simplify permutations
        permute_instance = permute.permute(order)
        if self.eom_type in ['ip', 'ea']:
            self.ade = ionisation(self.eom_type, self).method()

    def fetch(self, focus, mode='reference', add=None):
        #get a diagram record

        haul = []
        for x in self.ade:
            if mode == 'reference' and x['reference'] in focus: haul.append(x)

        if not add == None:
            for x in haul: add.append(x)
            
        return haul
        
    def construct(self):
        #use Sympy to construct exponential series

        #define symbols for amplitude operators
        R, t1, t2, t3, t4 = ring('T_1, T_2, T_3, T_4', QQ)
        t = [t1, t2, t3, t4]

        #construct raw expansion (Sympy internal)
        expansion_sympy = Rational(1)
        for i in self.level:
            k = 'SDTQ'.find(i)
            expansion_sympy *= rs_exp(t[k], t[k], self.order+1)

        #convert to Python readable form
        raw = srepr(expansion_sympy)

        #parse raw into operator and series blocks
        series_start = raw.find('[')
        operator_block  = raw[:series_start]
        series_block = raw[series_start+1:-2] + ')'

        #get amplitude operators
        start, end = operator_block.find('((') + 2, operator_block.find('))') + 1
        self.operators = operator_block[start:end].replace('Symbol(','').replace(')','').split(',')

        self.terms = []
        raw_terms = list(series_block[1:-2].split('), ('))

        for term in raw_terms:
            operator = [int(i) for i in term[1:term.find('),')].split(',')]
            name = ''.join([str(i) for i in operator])

            factor = [int(x) for x in term[term.find('),')+2:].split('/')]
            if factor == [1]: factor = [1, 1]
            
            self.terms.append([name, factor, operator])

        self.len = len(self.terms)

    def to_cluster_order(self):
        #reduce order - Sympy order n is terms containing upto T^(n-1) eg T_1"(n-1) T_2^(n-1)
        #cluster order n means T_m^n contributes m*n so T_1^2 T_2 is order 2+2
        
        #get valid terms for required order
        valid = [True] * self.len
        for n, term in enumerate(self.terms):

            #allow R only terms at this stage
            if term[0] == '0000' and self.eom: continue

            #running sum of orders over operators in term
            order = sum([i*(m+1) for m, i in enumerate(term[2])])
            n_amp = sum([i for i in term[2]])

            #valid if calculated order is less required order
            valid[n] = (order < self.order + 1)

            #check term has possible contractions
            required_order = self.order - 2 - order
            if valid[n]: valid[n] = self._get('i', required_order) != []
            if valid[n]: (max([len(i) for i in self._get('v', self._get('i', required_order))]) >= n_amp)

            #for connected diagrams no more than 4 terms
            if valid[n]: valid[n] = sum(term[2]) <= 4

        #remove invalid terms
        for n, term in enumerate(self.terms[:]):
            if not valid[n]: self.terms.remove(term)

        #add r to terms on right
        if self.eom:
            terms = []
            for series in range(len(self.level)):
                for term in self.terms:

                    order = sum([i*(m+1) for m, i in enumerate(term[2])])
                    if order < self.order - series + 1:
                        terms.append([term[0] + '{' + str(series+1) + '}'] + term[1:])

            self.terms = terms
 
        self.len = len(self.terms)

    def operator_vertex(self):
        #append the amplitude operator vertex type 

        enhanced = []
        vertices = [['+', '-'], ['+', '+', '-', '-'], ['+', '+','+',  '-', '-', '-'],
                    ['+','+','+','+','-','-','-','-']]

        for n, op in enumerate(self.operators):
            enhanced.append([op, vertices[n]])

        self.operators = enhanced.copy()

    def eom_id(self, id): 

        return id[id.find('{')+1] 

    def do_latex(self):
        #construct a Latex string of expansion
        
        latex = '$'
        for term in self.terms:

            latex += '\\frac{' + str(term[1][0]) + '}{' + str(term[1][1]) + '}'
            for i in range(len(self.operators)):
                if term[2][i] != 0: latex += 'T_' + str(i+1)
                if term[2][i] > 1: latex += '^{' + str(term[2][i]) + '}'

            if self.eom: latex += ' R_{' + str(self.eom_id(term[0])) + '}'
            if sum(term[2]) == 0: latex += '1'
            
            latex += ' + '

        latex = latex.replace('\\frac{1}{1}','')[:-2] + '$'

        return latex

    def do_terms(self):
        #evaluate terms for a specific level

        for n_term, term in enumerate(self.terms):

            #vertices   
            vertex = [] ; t = []
            for n, i in enumerate(term[2]):

                if i != 0: 
                    t.append(self.operators[n][1])
                    for j in range(i-1):
                        t.append(self.operators[n][1])

            vertex = t
            if self.eom: vertex.append([['+','-'], ['+','+','-','-'],['+','+','+','-','-','-'],
                                        ['+','+','+','+','-','-','-','-']][int(self.eom_id(term[0]))-1])
            if (vertex == []) and (not self.eom): vertex = [['0']]

            #interaction number
            l = {'E':0, 'S':1, 'D':2, 'T':3, 'Q':4}[self.type]
            interaction_number = 0

            for v in vertex:
                interaction_number += v.count('+')
            
            interaction_number = l - interaction_number

            #append vertex and interaction number and R type to terms properties
            self.terms[n_term] =  self.terms[n_term][:3] + [vertex]
            self.terms[n_term] += [interaction_number]

    def contractions(self, id, seed):

        #null vertex
        if id[:4] == '0000' and (not self.eom or (seed == 0)): 
            return seed

        #validate connection counts
        validate = lambda p, m: (p.count('+') < (m+2)) and (p.count('-') < (m+2))
        
        #block into different operator types
        blocks = seed.count('|') + 1
        
        #operator types 0=T_1 1=T_2 etc
        block_types = [0]*int(id[0]) + [1]*int(id[1]) + [2]*int(id[2]) + [3]*int(id[3])
        if self.eom: block_types += [4]*int(self.eom_id(id))
       
        #slice information for each type of operator in p_string
        block_count = [block_types.count(0),
                       block_types.count(0)+block_types.count(1),
                       block_types.count(0)+block_types.count(1)+block_types.count(2),
                       block_types.count(0)+block_types.count(1)+block_types.count(2)+block_types.count(3)]
        if self.eom: block_count.append(block_count[3]+block_types.count(4))
        
        #raw permutations of seed string
        p_raw = permutations(seed)

        #process raw into ordered and validated list
        p_list = []
        for n, p in enumerate(p_raw):

            #check seperator allocation
            p = ''.join(p)
            if ('||' in p) or p.startswith('|') or p.endswith('|'): continue

            #split into individual operator blocks
            block = p.split('|')
            ordered = []

            #validate each block and order (with block)
            valid = True
            
            for m, b in enumerate(block):

                #validate each operator in block
                if valid:
                    if self.eom:
                        k = block_types[m] if block_types[m] != 4 else (int(self.eom_id(id)) - 1)
                    else:
                        k = block_types[m]
                    valid = validate(b, k)

                #sort b and add to the ordered operator list
                q = ''.join(sorted(b))
                ordered.append(q)            
            
            if valid:
                #sort within each operator type block
                reordered = (sorted(ordered[:block_count[0]]) + 
                             sorted(ordered[block_count[0]:block_count[1]]) + 
                             sorted(ordered[block_count[1]:block_count[2]]) +
                             sorted(ordered[block_count[2]:block_count[3]])) 

                if self.eom: reordered += sorted(ordered[block_count[3]:block_count[4]])

                #concatenate operators
                p_list.append('|'.join(reordered))

        #get unique entries
        p_list = list(set(p_list))

        return p_list

    def diagram_dictionary(self, type):
        #make a dictionary out of the diagrams for the terms

        self.diagrams = {}  

        #define variable type
        self.type = type

        #enhance root terms lists
        self.do_terms()

        for term in self.terms:

            interaction_number = term[4]
            id = '' if self.eom else term[0]

            interactions = self._get('i', interaction_number, id)
            vertices = self._get('v', interactions)

            term_diagram = {}
            for n, vertex  in enumerate(vertices):

                #for eom vertex 0 cannot connect as has no single vertex
                if self.eom and (vertex == ['0']):
                    continue

                seed = ''.join(vertex) + '|' * (len(term[3])-1)
                term_diagram[interactions[n]] = self.contractions(term[0], seed) 

            self.diagrams[term[0]] = term_diagram

    def _get(self, code, source, id = '', raw = True):
        #get list of all Shavitt & Bartlett diagram references in expansion
        
        if code == 'd':
            reference_list = [x[source] for x in self.ade]

            return reference_list
        
        #get all Hamiltonians with interaction requested
        if code == 't':
            for term in self.terms:
                if term[0] == source: return term

            return []

        #given an interaction number get a Hamiltonians ids with that number
        if code == 'i':
            interactions = []

            for k in self.interaction.keys():

                if self.interaction[k][0] == source:

                    #connected diagrams only
                    if id != '':

                        term_vertices =  len(self._get('t', id)[3])
    
                        if len(self.vertex[k]) >= term_vertices: 
                            interactions.append(k)

                            #like vertices - term vertex set
                            vertices = []
                            for i in self._get('t', id)[3]:
                                vertices += i

                            interaction_counts_term    = [vertices.count(s) for s in ['0', '+', '-']]
                            interaction_counts_element = [self.vertex[k].count(s) for s in ['0', '+', '-']]

                            #must be enough vertices in term to accomodate Hamiltonian element
                            valid = True
                            for i in range(3):
                                if valid: valid = interaction_counts_element[i] <= interaction_counts_term[i]

                            if not valid: interactions.pop()
                    else:
                        interactions.append(k)

            return interactions

        #given a list of Hamiltonian ids get list of vertices
        if code == 'v':
            vertices = []
            for id in source:
                vertices.append(self.vertex[id])

            return vertices

        #return from diagram list Shavitt and Bartlett reference record
        if code == 'r':
            valid = True in [i['reference'] == source for i in self.ade]
            value = [i for i in self.ade if i['reference'] == source][0] if valid else {}

            if raw: return value
            
            for k, v in zip(value.keys(), value.values()):
                print('{:10}       {}'.format(k,v))           

        #return from diagram list s-string record 'Hamiltonian':term eg '+|--:+-|++--'
        if code == 'c':
            h, t = source.split(':')
            amplitudes = t.split('|')
            counts = [str(amplitudes.count(t)) for t in ['+-', '++--', '+++---', '++++----']]
            id = ''.join(counts)  

            #get diagram list entry
            selected = [i for i in self.ade if (i['contraction'] == h) and (i['id'][:4] == id)]

            value = selected[0] if selected != [] else {}

            if raw: return value

            for k, v in zip(value.keys(), value.values()):
                print('{:10}       {}'.format(k,v))

    def custom_series(self, order, series):
        #process a custom series to internal format

        custom_series = []
        amplitude_symbols = ['T_1', 'T_2', 'T_3', 'T_4']
        self.order = {'E':2,'S':3, 'D':4, 'T':5, 'Q':6}[order]
        
        #reduce order for eom as r amplitude adds 1
        if self.eom: self.order -= 1
        
        terms = series.split('+')

        for term in terms:
            amplitudes = [i.strip() for i in term.split(' ') if i != '']
            amplitude_list = [amplitudes.count(i) for i in amplitude_symbols]
            id = ''.join([str(amplitudes.count(i)) for i in amplitude_symbols])

            factor = [i for i in amplitudes if 'frac' in i]
            if factor != []:
                factor = factor[0].replace('\\frac', '', 1)[1:-1].split('}{')
            else:
                factor = [1, 1]
            custom_series.append([id, factor, amplitude_list])
            self.terms = custom_series

        #add r to terms on right
        if self.eom:
            terms = []
            level = 2 if level == '' else len(level)
            
            for series in range(level):
                for term in self.terms:

                    i = sum([i*(m+1) for m, i in enumerate(term[2])])
                    if i < self.order - series + 1:
                        terms.append([term[0] + '{' + str(series+1) + '}'] + term[1:])

            self.terms = terms

        #add vertex to operator definition
        self.operators = amplitude_symbols
        self.operator_vertex()

        #make a dictionary of diagram types
        self.diagram_dictionary(order)

    def order_by_reference(self):
        #impose an order on the diagram definition list

        _nsre = re.compile('([0-9]+)')
        def convert(x):
            return [int(text) if text.isdigit() else text.lower() for text in re.split(_nsre, x['reference'])]

        self.ade.sort(key=convert)

class labels(object):
    #class to manage label assignment

    def __init__(self, type):

        self.type = type
        label_set = {'E':2, 'S':2, 'D':2, 'T':3, 'Q':4}[type]

        cache = {'-': ['i','j','k','l','m','n'], '+': ['a','b','c','d','e','f']}
        self.cache = {'+':{'e': cache['+'][:label_set], 'i':cache['+'][max(label_set, 2):]},
                      '-':{'e': cache['-'][:label_set], 'i':cache['-'][max(label_set, 2):]}}

    def refresh(self):
        #reinstate the cache 

        self.__init__(self.type)

    def _get(self, _with, _from, _at=1, nopop=False):
        #get from _with ('p'/'h') _from ('e'/'i') _at position

        if self.cache[_with][_from] == []: return ''

        _chr = ''
        _chr += self.cache[_with][_from][_at-1]
        if not nopop:
            del self.cache[_with][_from][_at-1]

        return _chr

    def replace_all(self, _in, _type):
        #replace all external signs

        for i in _in[:]:
            if (i in _type) and (i == '+'): _in = _in.replace('+', self._get('+', 'e'), 1)
            if (i in _type) and (i == '-'): _in = _in.replace('-', self._get('-', 'e'), 1)

        return _in

    def replace_near(self, op, amp, labels):
        #replace nearest

        amp_list, op_list =  amp, op.split('|')

        a = amp_list[0][::-1].replace(op_list[0], labels[0], 1)[::-1]
        b = amp_list[1].replace(op_list[1], labels[1], 1)

        return a + '|' + b        

class diagrams(object):
    #class to evaluate diagrams

    def __init__(self, expansion):

        self.expansion = expansion
        self.labels = labels(self.expansion.type)
        self.eom = self.expansion.eom
        
        #get the diagram sign definitions from text file and load into dictionary list
        from inspect import getframeinfo, currentframe
        from os.path import dirname, abspath
        f    = getframeinfo(currentframe()).filename
        path = dirname(abspath(f))
        file = '\\eom_signs.txt' if self.eom else '\\cluster_signs.txt'
        
        self.sign_definitions = []
        with open(path + file, 'r') as f:
            for line in f:
                if line.strip():  
                    self.sign_definitions.append(ast.literal_eval(line.strip()))

    def diagram_sign(self, diagram_string):
        #return the sign associated with the diagram string: Shavitt & Bartlett Rule 8

        expansion_order =  {'E':0, 'S':1, 'D':2, 'T':3, 'Q':4}[self.expansion.type]
        
        #down (-) lines
        h = diagram_string.count('-') + expansion_order

        #loops 
        l = expansion_order
        for t in diagram_string.split('|'):
            l += t.count('+-')

        return (-1) ** (h + l), [h, l]

    def equivalent_lines(self, diagram_string):
        #return the number of equivalent lines: Shavitt & Bartlett Rule 6

        equivalent = 0
        for t in diagram_string.split('|'):
            equivalent += t.count('++') + t.count('--')

        return equivalent

    def equivalent_vertices(self, diagram_string, amplitude_string):
        #return the number of equivalent vertices: Shavitt & Bartlett Rule 7

        #if more than one amplitude remove last one so R can't match with a T
        if self.expansion.eom and (diagram_string.count('|') != 0):
            diagram_string   = '|'.join(diagram_string.split('|')[:-1])
            amplitude_string = '|'.join(amplitude_string.split('|')[:-1])

        amplitude_type = [len(i)//2 for i in amplitude_string.split('|')]

        counts_p , counts_h, counts_ph  = [0]*max(amplitude_type), [0]*max(amplitude_type), [0]*max(amplitude_type)
        p =  [i == '+'  for i in diagram_string.split('|')]
        h =  [i == '-'  for i in diagram_string.split('|')]
        ph = [i == '+-' for i in diagram_string.split('|')]

        for n, b in enumerate(p):
            if b: counts_p[amplitude_type[n]-1] += 1
        for n, b in enumerate(h):
            if b: counts_h[amplitude_type[n]-1] += 1
        for n, b in enumerate(ph):
            if b: counts_ph[amplitude_type[n]-1] += 1

        equivalent = counts_p.count(2) + counts_h.count(2) + counts_ph.count(2)

        return equivalent

    def diagram_factor(self, diagram_string, amplitude_string):
        #overall factor

        return self.equivalent_lines(diagram_string) + self.equivalent_vertices(diagram_string, '|'.join(amplitude_string))

    def diagram_permutations(self, diagram_labels):
        #determine the permutations factor

        #reduce labels to just external labels
        labels = diagram_labels[0] 
        for label in diagram_labels[1].split('|'):
            labels += ',' + label
        labels = labels.replace('f','').replace('n','')
        if self.expansion.type in ['Q','T', 'D', 'S']: labels = labels.replace('e','').replace('m','')
        if self.expansion.type in ['T','D','S']: labels = labels.replace('d','').replace('l','')
        if self.expansion.type in ['D','S']: labels = labels.replace('c','').replace('k','')

        #copy of labels for particle and hole lines
        p = labels[:].replace('i','').replace('j','').replace('k','').replace('l','').split(',')
        h = labels[:].replace('a','').replace('b','').replace('c','').replace('d','').split(',')

        #remove null strings and sort 
        p = [i for i in p if i != '']
        h = [i for i in h if i != '']
        
        p.sort() ; h.sort()
        permutation = ''
        if self.expansion.type in ['S', 'D']:
            if len(p) > 1: permutation += '\\hat{P}(' + ''.join(p) + ') '
            if len(h) > 1: permutation += '\\hat{P}(' + ''.join(h) + ') '
            return permutation

        elif self.expansion.type in ['T', 'Q']:
            p.sort(key=lambda l: len(l))
            h.sort(key=lambda l: len(l))

            #tidy up a/b/c -> abc
            perm_p, perm_h = '', ''
            if len(p) > 1: 
                perm_p = '\\hat{P}(' + '/'.join(p) + ') '
                if all([len(i) == 1 for i in p]): perm_p = perm_p.replace('/','')
            if len(h) > 1: 
                perm_h += '\\hat{P}(' + '/'.join(h) + ') '
                if all([len(i) == 1 for i in h]): perm_h = perm_h.replace('/','')

            return perm_p + perm_h

        return  ''

    def diagram_sigma(self, diagram_labels):
        #determine indices for summation
        
        #convert to string and get unique set of labels
        diagram_labels = ''.join(diagram_labels)
        labels = set(diagram_labels)

        sigma = ''
        #test for repeated indices
        for l in labels:
            if (diagram_labels.count(l) > 1): sigma += l

        return sigma.replace('|', '')

    def diagram_latex(self, diagram_definition):
        #generate the Latex expression for diagram

        #factor
        value = 2 ** diagram_definition['factor']
        factor = '' if value == 0 else '\\frac{1}{' + str(value) + '}'
        #sign
        sign = '' if diagram_definition['sign'][0] == 1 else '-'
        #permutation
        value = diagram_definition['permutation']
        permutation = '' if value == '' else value
        #summation
        value = diagram_definition['sigma']
        sigma = '' if value == '' else ' \\displaystyle \\sum_{' + value + '}'

        #Hamiltonian operator
        h = diagram_definition['labels'][0]
        operator = ' f_{' + h + '}' if len(h) == 2 else ' \\langle ' + h[:2] +'\\Vert ' + h[2:] + ' \\rangle'

        #amplitude operators
        amplitudes = ''
        a = diagram_definition['labels'][1]
        if a != '':
            for t in a.split('|'):
                type = len(t)//2
                amplitudes += ' t^{' + t[:type] + '}_{' + t[type:] + '}'
        
        if self.eom:
            amplitudes = amplitudes[::-1].replace('t', 'r', 1).replace('rt','tr')[::-1]
            
        return sign + factor + permutation + sigma + operator + amplitudes


    def diagram_formula(self, diagram_definition):
        #generate a plain formula suitable for comment line

        #sign
        formula = '' if diagram_definition['sign'][0] == 1 else '-'
        #factor
        factor = (str((0.5 ** diagram_definition['factor'])) + '00')
        factor = ''if factor == '1.000' else '0' + factor.replace('0','') + ' '
        #permutation
        formula += factor + diagram_definition['permutation'].replace('\\hat{P}','P')
        #labels 
        l = [x.split('|') for x in diagram_definition['labels']]
        labels = [re.sub(r'([a-z])', r'\1,', x)[:-1] for x in [x for xs in l for x in xs]]
        #operators
        operators = diagram_definition['code'][diagram_definition['code'].find("',")+3:-1]
        operators = operators.replace('o','').replace('v','').replace(',','').replace('[]','').split(' ')

        for l, x in zip(labels, operators):
            if x == 'gs':
                formula += ' <' + l[:3] + '||' + l[4:] + '>'
            if x == 'fs':
                formula += ' f(' + l + ')'
            if (x[0] in ['t', 'r']):
                formula += ' ' + x + '(' + l + ')'

        return formula.strip()
        
    def order_operator(self, type, string):
        #put operator string in correct order

        p = 'cdef' ; h = 'klmn'

        if type == 'pp': return  string[::-1]
        if (type == 'hp') and (string[0] in p): return string[::-1]

        return string

    def diagram_code(self, diagram_definition):
        #generate Python code for diagram

        no_amplitude = diagram_definition['labels'][1] == ''

        #sign and factor
        diagram = '' if diagram_definition['sign'][0] == 1 else '-'
        f = '' if diagram_definition['factor'] == 0 else str(0.5**diagram_definition['factor']) + ' * '
        diagram += f + 'np.einsum(\''

        #einsum string
        diagram += diagram_definition['labels'][0] + ','
        if no_amplitude: diagram = diagram[:-1]
        diagram += diagram_definition['labels'][1].replace('|', ',') + '->'
        
        #eom order one less due to r amplitude
        shift = 1 if self.expansion.eom else 2
        diagram += 'abcd'[:self.expansion.order-shift] + 'ijkl'[:self.expansion.order-shift] + '\', '

        #operators
        op = 'fs[' if len(diagram_definition['labels'][0]) == 2 else 'gs['
        for s in diagram_definition['labels'][0]:
            if s in 'ijklmn': op += 'o,'
            if s in 'abcdef': op += 'v,'
        diagram += op[:-1] + '], '

        #amplitudes
        if not no_amplitude:
            diagram += ', '.join(['t' + ['s','d','t','q'][len(i)//2 - 1] for i in diagram_definition['labels'][1].split('|')]) + ')'
            if self.expansion.eom:
                diagram = diagram[::-1].replace('t', 'r', 1).replace('rt','tr')[::-1]
            
        else:
            diagram = diagram[:-2] + ')'

        return diagram

    def sb_reference(self, type, diagram, amplitudes):
        #return a reference to the diagram from Shavitt & Bartlett

        library_string = diagram + ':' + '|'.join(amplitudes)
        
        #eom order one less due to r amplitude
        shift = 1 if self.expansion.eom else 2

        sb_lib = self.sign_definitions[self.expansion.order-shift]

        return sb_lib.get(library_string, '')

    def allocate_labels(self):
        #assign the internal and external labels

        ade = []
        #loop over terms
        for term in self.expansion.terms:

            id = term[0] ; term_amplitudes = [''.join(i) for i in term[3]]

            #loop over Hamiltonian types for term
            for hamiltonian in self.expansion.diagrams[id].keys():

                #loop over diagrams
                for diagram in self.expansion.diagrams[id][hamiltonian]:

                    diagram_definition = {'id'    : id + '(' + hamiltonian + ')'}
                    f = {'pp': lablib.pp, 'hh': lablib.hh, 'ph': lablib.ph, 'hp': lablib.hp,
                         'ppph': lablib.ppph, 'hphh': lablib.hphh, 'hhhh': lablib.hhhh, 'pppp': lablib.pppp,
                         'phph': lablib.phph, 'phpp': lablib.phpp, 'hhhp': lablib.hhhp, 'hhpp': lablib.hhpp,
                         'pphh': lablib.pphh}[hamiltonian]

                    #add the labels
                    label_data = f(self, hamiltonian, diagram, term_amplitudes)
                    diagram_definition['labels'] = label_data[:-1]
                    #add labeling algorithm
                    diagram_definition['algorithm'] = label_data[-1]
                    #add sign of diagram
                    diagram_definition['sign']   = self.diagram_sign(diagram)
                    #add multiplicative factor
                    diagram_definition['factor'] = self.diagram_factor(diagram, term_amplitudes)
                    #add summation indices
                    diagram_definition['sigma'] = self.diagram_sigma(diagram_definition['labels'])
                    #add permutation factor to definition
                    diagram_definition['permutation'] = self.diagram_permutations(diagram_definition['labels'])
                    #add latex expression to definition
                    diagram_definition['latex'] = self.diagram_latex(diagram_definition)
                    #add Python code
                    diagram_definition['code'] = self.diagram_code(diagram_definition)
                    #formula
                    diagram_definition['formula'] = self.diagram_formula(diagram_definition)
                    #add Shavitt & Bartlett reference
                    diagram_definition['reference'] = self.sb_reference(self.expansion.type, diagram, term_amplitudes)
                    #add operator contraction string
                    diagram_definition['contraction'] = diagram

                    self.labels.refresh()
                    
                    ade.append(diagram_definition)
          
        return ade
    
    def custom_disconnected_diagram():
        #append disconnected diagram for perturbative triples
        
        custom = {'id': '1000(pphh)', 'labels': ('jkbc', 'ai'), 'algorithm': '[]', 'sign': (1, [2, 2]), 'factor': 0,
        'sigma':'', 'permutation': '\\hat{P}(i/jk) \\hat{P}(a/bc)',
        'latex': '\\frac{1}{1}\\hat{P}(i/jk) \\hat{P}(a/bc) \\displaystyle \\langle jk\\Vert bc \\rangle t^{a}_{i}',
        'code': "np.einsum('jkbc,ai->abcijk', gs[o, o, v, v], ts)", 'formula':'P(i/jk) P(a/bc) <jk||bc> ts(a,i)',
        'reference': '        T_{d}','contraction':''} 

        return custom

class ionisation(object):
    '''
    class to convert eom-ee code into eom-ip diagrams
    '''
    def __init__(self, ion, ade):

        self.expansion = ade
        self.ion = ion
        self.diagram = ade.diagram_class

    def method(self):
        #transforms ade eom-ee to eom-ip 

        ionised_ade = []
        
        for diagram in self.expansion.ade:
            
            line, permutation = diagram['code'].strip(), diagram['permutation']
            cluster_level = self.expansion.order - 1

            particles = ['a', 'b', 'c', 'd'] if self.ion == 'ip' else ['i', 'j', 'k', 'l']
            active_p = particles[:cluster_level]
                
            #parse components out of the 'code'
            idx = [line.find("'") + 1]
            idx.append(line.find("'", idx[0]))

            code = {'factor': line[:line.find("np.einsum")].strip(), 'arguments': line[idx[1] + 2 : line.rfind(")")],
                    'subscripts': line[idx[0]:idx[1]]}
            
            inputs, output_tensor = code['subscripts'].split('->')
            input_tensors = [t.strip() for t in inputs.split(',')]
            output_tensor = output_tensor.strip()

            #find frozen index candidate: the last active index on the last amplitude
            frozen_candidates = [x for x in input_tensors[-1] if x in active_p]
            if frozen_candidates == []: continue
            frozen = frozen_candidates[-1]
            
            frozen_position = input_tensors[-1].index(frozen)
            amplitude_order = int(diagram['id'][diagram['id'].find('{')+1])

            #determine parity swaps needed to bring to canonical position
            swaps_required = ((amplitude_order - 1) - frozen_position) if self.ion == 'ip' else ((2*amplitude_order - 1) - frozen_position)
            parity = (swaps_required % 2 != 0)

            #allow for renaming parity change, ie a_cijk ->abijk with c->b implying -1
            frozen_particle = particles.index(frozen)
            parity = ((cluster_level - 1 - frozen_particle) % 2) ^ parity
           
            #remove the frozen index from the inputs and output_tensors
            replacement_inputs  = [t.replace(frozen, '') for t in input_tensors]
            replacement_outputs = output_tensor.replace(frozen, '')

            #construct label mapping to a contiguous sequence of active labels
            remaining_particles = [ idx for idx in replacement_outputs if idx in active_p]
            label_map = {x: active_p[i] for i, x in enumerate(remaining_particles)}

            #map tensor subscripts using constrained map
            final_inputs = []
            for tensor in replacement_inputs:
                for o, n in label_map.items():
                    tensor = tensor.replace(o, n)
                final_inputs.append(tensor)

            for o, n in label_map.items():
                replacement_outputs = replacement_outputs.replace(o, n)
                
            replacement_subscripts = (",".join(final_inputs) + "->" + replacement_outputs)
            diagram['labels'] = (final_inputs[0], '|'.join(final_inputs[1:]))
            
            #filter and update permutations
            diagram['permutation'] = self.expansion.diagram_class.diagram_permutations(diagram['labels'])

            #apply parity sign modifications

            if parity:
                diagram['sign'] = (-diagram['sign'][0], diagram['sign'][1])
                code['factor'] = code['factor'][1:] if code['factor'].startswith('-') else '-' + code['factor']

            #update the rest of ade dictionary
            diagram['code'] = f"{code['factor']}np.einsum(" f"'{replacement_subscripts}'," f"{code['arguments']})"
            diagram['formula'] = self.expansion.diagram_class.diagram_formula(diagram)
            diagram['latex'] = self.expansion.diagram_class.diagram_latex(diagram)

            ionised_ade.append(diagram)

        return ionised_ade

e = expansion(order='S', series='1 + T_1')
for x in e.ade:
    print(x['reference'], x['code'])
