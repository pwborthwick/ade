from itertools import permutations, product

'''
    class to perform permutation computations on labeled diagrams. Valid for levels
    S,D,T and Q. Can handle --,---,----,-/--,--/--,-/--- and -/-/-- permutation types.
    Definitions are:
        --     P(ab)     ab - ba
        ---    P(abc)    abc - bac - cba - acb + bca + cab
        ----   P(abcd)   - abdc - acbd - adcb - bacd - bcda - bdac - cadb - cbad - cdba - dabc - dbca - dcab
                         + abcd + acdb + adbc + badc + bcad + bdca + cabd + cbda + cdab + dacb + dbac + dcba
        -/--   P(a/bc)   abc - bac - cba
        -/---  P(a/bcd)  abcd - bacd - cbad - bbca
        --/--  P(ab/cd)  abcd - cbad - dbca - -acbd - adcb + cdab
        -/-/-- P(a/b/cd) abcd - bacd - cbad - dbca - adcb - abdc + badc + cdab + dacb + dbac + bdca + cbda

    class writes a python einsum statement to implement the permutation.
'''

'''
   routine to simplify the permutations according to Shavitt & Bartlett Rule 10. We can remove
   a factor of 0.5 for each pair of external lines accosiated with equivalent vertices. For
   -- the permutation is removed, for --- it goes to -/-- and for ----, -/-/-- it goes to -/-/--
   and --/-- respectively.
'''

class permute(object):

    def __init__(self, order):

        self.sigma = {'E': '', 'S': 'ai', 'D': 'abij', 'T': 'abcijk', 'Q': 'abcdijkl'}[order]
        self.order = order
        
    def do_encode(self, diagram_permutation):
        
        #determine the category of permutation
        diagram_permutation = diagram_permutation.replace('\\hat{P}(','').replace(')','')
        self.stencil = ''.join(['-' if c.isalpha() else c for c in diagram_permutation]).split()
        self.diagram_permutation = diagram_permutation.split()

        #do we have a product?
        cross_term = (len(self.diagram_permutation) == 2)

        if cross_term:
            #cartesian product - P*P
            terms = [list(p) for p in product(self.encode_permutation(0),
                                      self.encode_permutation(1))]
            parity = [list(p) for p in product(self.get_parity_list(0), self.get_parity_list(1))]
            self.parity = [p[0]*p[1] for p in parity][1:]
        else:
            #simple operator - P
            terms = self.encode_permutation(0, increment_list_level=True)
            self.parity = self.get_parity_list(0)[1:]

        self.terms = terms[1:]

    def encode_permutation(self, index, increment_list_level=False):
        #permutation operator is a single instance of eg a/b/cd

        permutation_operator = self.diagram_permutation[index]
        form = self.stencil[index]

        n = len(permutation_operator)
        order = len(self.sigma)//2
        
        def get_permutation_parity(p):
            #determine the parity of the permutation
            
            inversions = 0
            p_list = list(p)
            n = len(p_list)
            for i in range(n):
                for j in range(i + 1, n):
                    if p_list[i] > p_list[j]:
                        inversions += 1
            return {0 : +1, 1: -1}[inversions % 2]

        def get_replacement_dictionary(permutation_operator):
            #construct a replacement dictionary for letters into index eg abij i->2
            replacement_dictionary = {}
            for p in permutation_operator:
                if p.isalpha(): replacement_dictionary[p] = str(self.sigma.find(p))

            return replacement_dictionary

        def do_exchange(s, p):
            #first pair operate first
            for q in [(x,y) for x,y in zip(p[::2], p[1::2])]:
                i, j = sorted(q)
                s = ''.join((s[:i], s[j], s[i+1:j], s[i], s[j+1:]))
            return s

        dictionary = get_replacement_dictionary(permutation_operator)
        permutation_list = [[[i for i in permutation_operator.replace('/','')], 1]]

        #for ab type permutations
        if form == '--':
            a, b = permutation_list[0][0]
            permutation_list += [[b,a]]
            
        #for abc Triples permutations
        if form == '---':
            a, b, c = permutation_list[0][0]
            permutation_list += [[b,a,c]]+[[a,c,b]]+[[c,b,a]]+[[b,c,a]]+[[c,a,b]]
                                 
        #for a/bc, i/jk Triples permutations
        if form == '-/--':
            a, b, c = permutation_list[0][0]
            sigma = self.sigma[order:] if 'i' in ''.join(permutation_list[0][0]) else self.sigma[:order]
            for exchange in [[b,a],[c,a]]:
                f = do_exchange(sigma, [sigma.index(y) for x in exchange for y in x])
                permutation_list += [list(f)]
  
        #for abcd Quadruples permutations
        if form == '----':
            a, b, c, d = permutation_list[0][0]
            sigma = self.sigma[order:] if 'i' in ''.join(permutation_list[0][0]) else self.sigma[:order]

            exchange_list = [[b,a]]+[[c,b]]+[[d,c]]+[[c,a]]+[[d,a]]+[[d,b]]
            exchange_list += [[c,d,a,b]]+[[b,a,c,a]]+[[d,b,c,b]]+[[c,a,b,a]]+[[c,b,d,b]]
            exchange_list += [[d,a,c,a]]+[[c,a,d,a]]+[[d,a,b,a]]+[[d,b,c,a]]+[[c,b,d,a]]+[[b,a,d,a]]
            exchange_list += [[d,a,c,a,b,a]]+[[c,a,d,a,b,a]]+[[d,b,b,a,c,a]]+[[b,a,d,b,c,a]]+[[c,b,b,a,d,a]]+[[b,a,c,b,d,a]]
            for exchange in exchange_list:
                f = do_exchange(sigma, [sigma.index(y) for x in exchange for y in x])
                permutation_list += [list(f)]
            
        #for ab/cd, ij/kl Quadruples permutations      
        if form == '--/--':
            a, b, c, d = permutation_list[0][0]
            sigma = self.sigma[order:] if 'i' in ''.join(permutation_list[0][0]) else self.sigma[:order]

            for exchange in [[c,a]]+[[d,a]]+[[c,b]]+[[d,b]]+[[c,a,d,b]]:
                f = do_exchange(sigma, [sigma.index(y) for x in exchange for y in x])
                permutation_list += [list(f)]
            
        #for a/bcd, i/jkl Quadruples permutations        
        if form == '-/---':
            a, b, c, d = permutation_list[0][0]
            sigma = self.sigma[order:] if 'i' in ''.join(permutation_list[0][0]) else self.sigma[:order]

            for exchange in [[b,a],[c,a],[d,a]]:
                f = do_exchange(sigma, [sigma.index(y) for x in exchange for y in x])
                permutation_list += [list(f)]
                        
        #for a/b/cd, i/j/kl Quadruples permutations
        if form == '-/-/--':
            a, b, c, d = permutation_list[0][0]
            sigma = self.sigma[order:] if 'i' in ''.join(permutation_list[0][0]) else self.sigma[:order]

            for exchange in [[c,a],[d,a],[b,a],[c,b],[d,b]]:
                f = do_exchange(sigma, [sigma.index(y) for x in exchange for y in x])
                permutation_list += [list(f)]
            for exchange in [[a,c,d,b]]+[[a,d,b,c]]+[[c,b,a,b]]+[[b,d,a,b]]+[[a,c,a,b]]+[[a,d,a,b]]:
                f = do_exchange(sigma, [sigma.index(y) for x in exchange for y in x])
                permutation_list += [list(f)]
            
        #rewrite the identity permutation        
        permutation_list[0][0] =[1]

        if increment_list_level:
            permutation_list = [[p] for p in permutation_list]
            
        return permutation_list

    def get_parity_list(self, index):
        #get the parities of expressions
        
        form = self.stencil[index]

        if form == '--':
            parity_list = [+1,-1]
        if form == '---':
            parity_list = [+1,-1,-1,-1,+1,+1]                              
        if form == '-/--':
            parity_list = [+1,-1,-1]
        if form == '----':
            parity_list = [+1,-1,-1,-1,-1,-1,-1,+1,+1,+1,+1,+1,+1,+1,+1,+1,+1,+1,-1,-1,-1,-1,-1,-1]
        if form == '--/--':
            parity_list = [+1,-1,-1,-1,-1,+1]
        if form == '-/---':
            parity_list = [+1,-1,-1,-1]
        if form == '-/-/--':
            parity_list = [+1,-1,-1,-1,-1,-1,+1,+1,+1,+1,+1,+1]

        return parity_list
        
    def decode_term(self, diagram, left = 'T'):

        def do_einsum_target(p):
            #add residual to target

            op = [''.join(p[0])]
            i = len(self.sigma)//2

            if len(p) == 1: return op[0]+'ijkl'[:i] if 'a' in op[0] else 'abcd'[:i] + op[0]

            op.append(''.join(p[1]))

            return op[0]+op[1] if 'a' in op[0] else op[1]+op[0]

        s = left + ' += t'
        for p, i in zip(self.terms, self.parity):

            p = [ q for q in p if q != [[1],1]]

            if len(p) == 1:
                sign = '-' if i == -1 else '+'
                s += sign + "einsum('" + self.sigma + '->' + do_einsum_target(p) + "',t)"

            if len(p) == 2:
                sign = '-' if i == -1 else '+'
                s += sign + "einsum('" + self.sigma + '->' + do_einsum_target(p) + "',t)"

        return s

    def simplify_permutations(self, ade):
        #rationalise permutations

        #helper routines
        def is_candidate(diagram):

            #code labels
            amplitude_labels = (diagram['labels'][0] + '|' + diagram['labels'][1]).split('|')

            #must have a permutation and factor
            valid = diagram['permutation'] != ''
            valid = valid and (diagram['factor'] != 0)
            
            #must have at least one amplitude
            valid = valid and (len(amplitude_labels) != 1)

            if valid: return True, amplitude_labels
            return False, []

        def list_find(c, s):

            if not True in [True if c in x else False for i,x in enumerate(s)]: return -1
            return sum([i if c in x else 0 for i,x in enumerate(s)])

        def remove_labels(amplitude, labels):

            for x in labels:
                amplitude = amplitude.replace(x, '')

            return amplitude

        def has_permutation_doubles(amplitudes, external):

            p = ''.join([i for a in amplitudes for i in external if i == a ])
            
            if ('ij' in p) and ('ab' in p): return (True, 'ij,ab')
            if ('ij' in p): return (True, 'ij') 
            if ('ab' in p): return (True, 'ab')
            return (False, '')

        def has_permutation_triples(amplitudes, external):

            p = ''.join([i for a in amplitudes for i in external if i == a ])

            if (('ij' in p) or ('jk' in p) or ('ik' in p)): return (True, 1, remove_labels(p, external_labels[:3]))
            if (('ab' in p) or ('bc' in p) or ('ac' in p)): return (True, 0, remove_labels(p, external_labels[3:]))
            return (False, -1, '')
            
        def has_permutation_quadruples(amplitudes, external):

            p = ''.join([i for a in amplitudes for i in external if i == a ])

            if (('ij' in p) or ('ik' in p) or ('il' in p)): return (True, 1, remove_labels(p, external_labels[:4]))
            if (('jk' in p) or ('jl' in p) or ('kl' in p)): return (True, 1, remove_labels(p, external_labels[:4]))
            if (('ab' in p) or ('ac' in p) or ('ad' in p)): return (True, 0, remove_labels(p, external_labels[4:]))
            if (('bc' in p) or ('bd' in p) or ('cd' in p)): return (True, 0, remove_labels(p, external_labels[4:]))
            return (False, -1, '')

        def get_labels():
            #get internal labels, remove latex from permutations
            
            internal_labels = {'D':['k','l','c','d'],'T':['l','m','d','e'],
                               'Q':['m','n','e','f']}[self.order]
            external_labels = {'D':['a','b','i','j'],'T':['a','b','c','i','j','k'],
                               'Q':['a','b','c','d','i','j','k','l']}[self.order]    

            return internal_labels, external_labels    

        def do_doubles(mode, diagram):

            for p in mode.split(','):
                diagram['factor'] -= 1
                diagram['permutation'] = diagram['permutation'].replace('\\hat{P}('+p+')','').strip()
                diagram['code'] = diagram['code'].replace('0.5 * ','').replace('0.25 * ','0.5 * ')
                diagram['latex'] = diagram['latex'].replace('\\hat{P}('+p+')','').replace('\\frac{1}{2}','')
                diagram['latex'] = diagram['latex'].replace('\\frac{1}{4}','\\frac{1}{2}')
                diagram['formula'] = diagram['formula'].replace('0.5','').replace('0.25','0.5')              
                diagram['formula'] = diagram['formula'].replace('P('+p+')','')
                if diagram['factor'] == 0: break

        def do_triples(mode, diagram, script, external_labels):

            n = 3
            p = remove_labels(''.join(external_labels[script*n:script*n+n]), list(mode))+'/'+mode
            diagram['factor'] -= 1
            permutation = ('abc', p) if script == 0 else ('ijk', p)

            diagram['permutation'] = diagram['permutation'].replace(permutation[0], permutation[1])
            diagram['code'] = diagram['code'].replace('0.5 * ','').replace('0.25 * ','0.5 * ')
            diagram['latex'] = diagram['latex'].replace('\\hat{P}('+permutation[0],'\\hat{P}('+ permutation[1]).replace('\\frac{1}{2}','')
            diagram['latex'] = diagram['latex'].replace('\\frac{1}{4}','\\frac{1}{2}')
            diagram['formula'] = diagram['formula'].replace('0.5','').replace('0.25','0.5')              
            diagram['formula'] = diagram['formula'].replace('P('+permutation[0],'P('+permutation[1])

        def do_quadruples(mode, diagram, script, external_labels, permutations, q=None):

            n = 4
            if q == None:
                p = remove_labels(''.join(external_labels[script*n:script*n+n]), list(mode))+'/'+mode
                permutation = (permutations[-script], p)
            else:
                x = remove_labels(''.join(external_labels[script*n:script*n+n]), list(q[0]))
                if len(q) == 1: x = x[:-1] + '/' + x[-1] 
                permutation = (permutations[script], x+'/'+q[0])

            diagram['factor'] -= 1
            diagram['permutation'] = diagram['permutation'].replace(permutation[0], permutation[1])
            diagram['code'] = diagram['code'].replace('0.5 * ','').replace('0.25 * ','0.5 * ')
            diagram['latex'] = diagram['latex'].replace('\\hat{P}('+permutation[0],'\\hat{P}('+ permutation[1]).replace('\\frac{1}{2}','')
            diagram['latex'] = diagram['latex'].replace('\\frac{1}{4}','\\frac{1}{2}')
            diagram['formula'] = diagram['formula'].replace('0.5','').replace('0.25','0.5')              
            diagram['formula'] = diagram['formula'].replace('P('+permutation[0],'P('+permutation[1])
                  
        for diagram in ade:

            #initial suitablity
            valid, amplitudes = is_candidate(diagram)
            if not valid: continue

            id = diagram['reference']

            internal_labels, external_labels = get_labels()
            permutations = diagram['permutation'].replace('\\hat{P}(','').replace(')','').split()

            #superscript (contrascript) and subscript (coscript) list, and amplitude type list
            indices = [[x[:len(x)//2] for x in amplitudes[1:]], [x[len(x)//2:] for x in amplitudes[1:]]]
            amplitudes = [len(x) for x in amplitudes][1:]

            #loop over internal labels and find associated external label of opposite variance
            permutation_labels = []
            for q in internal_labels:
                index_type = 0 if (q in 'cdef')  else 1        
                index = [list_find(q, indices[index_type])][0] 
                            
                script = indices[(index_type+1) % 2][index]
                if (amplitudes[index] > 2) and (self.order == 'Q'): script = indices[index_type][index]
                                                                                         
                associated_label = remove_labels(script, internal_labels) if index != -1 else ''

                if associated_label not in internal_labels:
                    permutation_labels.append(associated_label)

            #for D order if amplitude types match for external labels can cancel
            if self.order == 'D':
                has_permutation, mode = has_permutation_doubles(permutation_labels, external_labels)
                if (has_permutation) and (amplitudes[0] == amplitudes[1]):
                    do_doubles(mode, diagram)     

            #for T if amplitude types match for external labels then can reduce --- to --/-
            if self.order == 'T':
                has_permutation, script, mode = has_permutation_triples(permutation_labels, external_labels)
                if not has_permutation: continue
                permutation_amplitudes = [amplitudes[y] for y in [indices[script].index(x) for x in list(mode)]]
                if permutation_amplitudes.count(permutation_amplitudes[0]) == len(permutation_amplitudes):
                    do_triples(mode, diagram, script, external_labels)

            #for Q if amplitude types are --/-- or ---- then we can reduce to -/-/-- and --/-- respectively
            if self.order == 'Q':
                has_permutation, script, mode = has_permutation_quadruples(permutation_labels, external_labels)
                if not has_permutation: continue
                if not '/' in permutations[-script]:
                    q = [len(y) if x in y else 0 for x in list(mode) for y in indices[script] ]
                    q = [sum(q[i:i + len(amplitudes)]) for i in range(0, len(q), len(amplitudes))]
                    q = [[x for x, y in zip(list(mode), q) if y == 1], [x for x, y in zip(list(mode), q) if y == 2]]
                    q = [''.join(y) for y in [x for x in q if len(x) != 1]]

                    do_quadruples(mode, diagram, script, external_labels, permutations, q=q)

                do_quadruples(mode, diagram, script, external_labels, permutations)
       
        return ade
    
##p = permute('Q')
##p.do_encode('\hat{P}(a/d/bc) \hat{P}(i/jk)')
##print(p.diagram_permutation)
###print(p.terms)
##p.decode_term('', left='t')
