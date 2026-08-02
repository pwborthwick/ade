'''
   this module implements the algorithms for labeling connected coupled-cluster
   diagrams. There are 56 algorithms which account for all possible Hamiltonian-
   amplitude connection schemes. They are grouped here by Hamiltonian operator
   type and then within each type by the number of amplitudes involved in the
   connections. Each routine returns the full einsum expression for left of the
   '->', and the algorithm employed in assigning the labels
'''
def pp(self, id, diagram, amplitudes):
    #pp 1-body Hamiltonian

    internal_label = self.labels._get('+', 'i')
    term_amplitude = amplitudes[0][::-1].replace('+', internal_label, 1)[::-1]
    term_amplitude = self.labels.replace_all(term_amplitude, '+-')

    external_label = self.labels._get('+', 'e')
    operator = external_label + internal_label

    return operator, term_amplitude, '[1]'

def hh(self, id, diagram, amplitudes):
    #hh 1-body Hamiltonian

    internal_label = self.labels._get('-', 'i')
    term_amplitude = amplitudes[0][::-1].replace('-', internal_label, 1)[::-1]
    term_amplitude = self.labels.replace_all(term_amplitude, '+-')

    external_label = self.labels._get('-', 'e')
    operator = internal_label + external_label 

    return operator, term_amplitude, '[2]'

def ph(self, id, diagram, amplitudes):
    #ph 1-body Hamiltonian

    return 'ai', '', '', '[0]'

def hp(self, id, diagram, amplitudes):
    #hp 1-body Hamiltonian

    internal_labels = [self.labels._get('+',  'i'),
                       self.labels._get('-', 'i')]

    if diagram == '+-':
        term_amplitude = amplitudes[0][::-1].replace('+', internal_labels[0], 1).replace('-', internal_labels[1], 1)[::-1]
        f = '[5]'
    if diagram == '+|-':
        term_amplitude = self.labels.replace_near(diagram, amplitudes, internal_labels)
        f = '[3]'
    if diagram == '-|+':
        term_amplitude = self.labels.replace_near(diagram, amplitudes, internal_labels[::-1])
        f = '[4]'
    term_amplitude = self.labels.replace_all(term_amplitude, '+-')

    operator = internal_labels[1] + internal_labels[0]

    return operator, term_amplitude, f

def ppph(self, id, diagram, amplitudes):
    #ppph 2-body Hamiltonian

    internal_label =   self.labels._get('+', 'i')

    term_amplitude = amplitudes[0][::-1].replace('+', internal_label, 1)[::-1]
    term_amplitude = self.labels.replace_all(term_amplitude, '+-')

    operator = (self.labels._get('+', 'e') + self.labels._get('+', 'e') + 
                internal_label + self.labels._get('-', 'e'))

    return operator, term_amplitude, '[6]'

def hphh(self, id, diagram, amplitudes):
    #ppph 2-body Hamiltonian

    internal_label = self.labels._get('-', 'i')

    term_amplitude = amplitudes[0][::-1].replace('-', internal_label, 1)[::-1]
    term_amplitude = self.labels.replace_all(term_amplitude, '+-')

    operator = (internal_label + self.labels._get('+', 'e') +
                self.labels._get('-', 'e') + self.labels._get('-', 'e'))

    return operator, term_amplitude, '[7]'

def hhhh(self, id, diagram, amplitudes):
    #hhhh 2-body Hamiltonian

    term_amplitude = '|'.join(amplitudes)
    internal_labels = [self.labels._get('+', 'i'), self.labels._get('+', 'i')]

    if diagram == '++':
        term_amplitude = term_amplitude.replace('++', ''.join(internal_labels[:2]), 1)
        f = '[8]'
    if diagram == '+|+':
        term_amplitude = self.labels.replace_near(diagram, amplitudes, internal_labels)
        amp = term_amplitude.split('|')
        term_amplitude = ''.join(self.labels.replace_all(amp[0], '+') + '|' + amp[1])
        f = '[9]'

    external_labels = [self.labels._get('+', 'e'), self.labels._get('+', 'e')]
    term_amplitude = self.labels.replace_all(term_amplitude, '+-')

    operator = ''.join(external_labels) + ''.join(internal_labels)

    return operator, term_amplitude, f

def pppp(self, id, diagram, amplitudes):
    #pppp 2-body Hamiltonian

    term_amplitude = '|'.join(amplitudes)

    internal_labels = [self.labels._get('-', 'i'), self.labels._get('-', 'i')]
 
    if diagram == '--':
        term_amplitude = term_amplitude.replace('--',  ''.join(internal_labels), 1)
        f = '[10]'
    if diagram == '-|-':
        term_amplitude = self.labels.replace_near(diagram, amplitudes, internal_labels)
        amp = term_amplitude.split('|')
        term_amplitude = ''.join(self.labels.replace_all(amp[0], '-') + '|' + amp[1])
        f = '[11]'
        
    external_labels = [self.labels._get('-', 'e'), self.labels._get('-', 'e')]
    term_amplitude = self.labels.replace_all(term_amplitude, '+-')

    operator =   ''.join(internal_labels) + ''.join(external_labels) 

    return operator, term_amplitude, f

def phph(self, id, diagram, amplitudes):
    #phph 2-body Hamiltonian

    interchange = False
    internal_labels = [self.labels._get('+', 'i'),
                       self.labels._get('-', 'i')]

    if diagram == '+-':
        term_amplitude = amplitudes[0].replace('+', internal_labels[0], 1).replace('-', internal_labels[1], 1)
        f = '[12]'
    if diagram == '+|-':
        term_amplitude = self.labels.replace_near(diagram, amplitudes, internal_labels)
        amp = term_amplitude.split('|')
        term_amplitude = ''.join(self.labels.replace_all(amp[0], '+-')) + '|' + amp[1].replace('+', self.labels._get('+', 'e'), 1)
        f = '[13]'
    if diagram == '-|+':
        term_amplitude = self.labels.replace_near(diagram, amplitudes, internal_labels[::-1])
        amp = term_amplitude.split('|')
        term_amplitude = ''.join(self.labels.replace_all(amp[0], '+-')) + '|' + amp[1]
        interchange = not interchange
        f = '[14]'
        
    external_labels = [self.labels._get('+', 'e'),
                       self.labels._get('-', 'e')]
    
    term_amplitude = self.labels.replace_all(term_amplitude, '+-')

    bra = external_labels[0] + internal_labels[1]
    if interchange: bra = bra[::-1]
    operator =  bra + external_labels[1] + internal_labels[0]

    return operator, term_amplitude, f

def phpp(self, id, diagram, amplitudes):
    #phpp 2-body Hamiltonian

    interchange = False
    internal_labels = [self.labels._get('+', 'i'),
                       self.labels._get('+', 'i'),
                       self.labels._get('-', 'i')]

    if diagram == '++-':
        term_amplitude = amplitudes[0].replace('++', ''.join(internal_labels[:2]), 1).replace('-', internal_labels[2], 1)
        external_label = self.labels._get('+', 'e')
        f = '[15]'
    if diagram == '+-|+':
        term_amplitude = self.labels.replace_near('+|+', amplitudes, internal_labels[:2])
        amp = term_amplitude.split('|') 
        external_label = self.labels._get('+', 'e', _at=len(amp[0])//2)
        f = '[16]'
        term_amplitude = amp[0][::-1].replace('-', internal_labels[2], 1)[::-1] +  '|' + amp[1]
    if diagram == '+|+-':
        term_amplitude = self.labels.replace_near('+|+', amplitudes, internal_labels[:2])
        amp = term_amplitude.split('|')
        term_amplitude = amp[0] + '|' + amp[1].replace('-', internal_labels[2], 1) 
        external_label = self.labels._get('+', 'e', _at=len(amp[0])//2)
        interchange = not interchange
        f = '[17]'
    if diagram == '++|-':
        term_amplitude = self.labels.replace_near(diagram, amplitudes, [internal_labels[1]+internal_labels[0], internal_labels[2]])
        amp = term_amplitude.split('|')  
        external_label = self.labels._get('+', 'e', _at=len(amp[0])//2 - 1)
        interchange = not interchange
        f = '[18]'
    if diagram == '-|++':
        term_amplitude = self.labels.replace_near(diagram, amplitudes, [internal_labels[2], internal_labels[0]+internal_labels[1]])
        amp = term_amplitude.split('|')
        external_label = self.labels._get('+', 'e', _at=len(amp[0])//2  + 1)
        f = '[19]'
    if diagram == '-|+|+':
        term_amplitude = self.labels.replace_near('-|+', amplitudes[:2], [internal_labels[2], internal_labels[0]])
        term_amplitude = term_amplitude + '|' + amplitudes[2].replace('+', internal_labels[1], 1)
        amp = term_amplitude.split('|')
        external_label = self.labels._get('+', 'e', _at=(len(amp[0]) + len(amp[1]))//2)
        f = '[20]'
    if diagram == '+|-|+':

        term_amplitude = self.labels.replace_near('+|-', amplitudes[:2], [internal_labels[0], internal_labels[-1]])
        term_amplitude = term_amplitude + '|' + amplitudes[2].replace('+', internal_labels[1],1)
        amp = term_amplitude.split('|')
        external_label = self.labels._get('+', 'e', _at=(len(amp[0]) + len(amp[1]))//2)
        f = '[21]'
    if diagram == '+|+|-':
        term_amplitude = self.labels.replace_near('+|-', amplitudes[1:], internal_labels[1:])
        term_amplitude = amplitudes[0][::-1].replace('+', internal_labels[0], 1)[::-1] + '|' + term_amplitude
        amp = term_amplitude.split('|')
        external_label = self.labels._get('+', 'e', _at=len(amp[0])//2)           
        interchange = not interchange
        f = '[22]'

    term_amplitude = self.labels.replace_all(term_amplitude, '+-')
    bra = internal_labels[2] + external_label
    if interchange: bra = bra[::-1]
    ket = ''.join(internal_labels[:2])

    return bra + ket, term_amplitude, f

def hhhp(self, id, diagram, amplitudes):
    #phpp 2-body Hamiltonian

    interchange = False
    internal_labels = [self.labels._get('-', 'i'),
                       self.labels._get('-', 'i'),
                       self.labels._get('+', 'i')]

    if diagram == '+--':
        term_amplitude = amplitudes[0].replace('--', ''.join(internal_labels[:2]), 1).replace('+', internal_labels[2], 1)
        external_label = self.labels._get('-', 'e')
        f = '[23]'
    if diagram == '+-|-':
        term_amplitude = self.labels.replace_near('-|-', amplitudes[:2], internal_labels[:2])
        amp = term_amplitude.split('|')
        term_amplitude = amp[0][::-1].replace('+', internal_labels[2], 1)[::-1] + '|' + amp[1]
        external_label = self.labels._get('-', 'e', _at=len(amp[0])//2)
        f = '[24]'
    if diagram == '-|+-':
        term_amplitude = self.labels.replace_near('-|-', amplitudes[:2], internal_labels[:2])
        amp = term_amplitude.split('|')
        term_amplitude = amp[0] + '|' + amp[1].replace('+', internal_labels[2], 1)
        external_label = self.labels._get('-', 'e', _at=len(amp[0])//2)
        interchange = not interchange
        f = '[25]'
    if diagram == '+|--':
        term_amplitude = self.labels.replace_near(diagram, amplitudes, [internal_labels[2], internal_labels[0]+internal_labels[1]])
        amp = term_amplitude.split('|')
        external_label = self.labels._get('-', 'e', _at=len(amp[0])//2  + 1)
        f = '[26]'
    if diagram == '--|+':
        term_amplitude = self.labels.replace_near(diagram, amplitudes, [internal_labels[1]+internal_labels[0], internal_labels[2]])
        amp = term_amplitude.split('|')
        external_label = self.labels._get('-', 'e', _at=len(amp[0])//2  - 1)
        interchange = not interchange
        f = '[27]'
    if diagram == '+|-|-':
        term_amplitude = self.labels.replace_near('+|-', amplitudes[:2], [internal_labels[2], internal_labels[0]])
        term_amplitude = term_amplitude + '|' + amplitudes[2].replace('-', internal_labels[1], 1)
        amp = term_amplitude.split('|')
        external_label = self.labels._get('-', 'e', _at=(len(amp[0]) + len(amp[1]))//2)
        f = '[28]'
    if diagram == '-|+|-':
        term_amplitude = self.labels.replace_near('-|+', amplitudes[:2], internal_labels[0]+internal_labels[-1]) 
        term_amplitude += '|' + amplitudes[-1].replace('-',internal_labels[1],1)
        amp = term_amplitude.split('|')
        external_label = self.labels._get('-', 'e', _at=(len(amp[0]) + len(amp[1]))//2)  
        f = '[29]'
    if diagram == '-|-|+':
        term_amplitude = self.labels.replace_near('-|+', amplitudes[1:], internal_labels[1:])
        term_amplitude = amplitudes[0][::-1].replace('-', internal_labels[0], 1)[::-1] + '|' + term_amplitude
        amp = term_amplitude.split('|')
        external_label = self.labels._get('-', 'e', _at=len(amp[0])//2)           
        interchange = not interchange
        f = '[30]'
        
    term_amplitude = self.labels.replace_all(term_amplitude, '+-')
    ket = internal_labels[2] + external_label
    if interchange: ket = ket[::-1]
    bra = ''.join(internal_labels[:2])

    return bra + ket, term_amplitude, f

def pphh(self, id, diagram, amplitude):
    #pphh 2-body Hamiltonian

    return 'abij', '', '', '[0]'

def hhpp(self, id, diagram, amplitudes):
    #hhpp 2-body Hamiltonian
        
    interchange = False
    internal_labels = [self.labels._get('+', 'i'),
                       self.labels._get('+', 'i'),
                       self.labels._get('-', 'i'),
                       self.labels._get('-', 'i')]
    
    if diagram == '++--':
        term_amplitude = amplitudes[0][::-1].replace('++', internal_labels[0]+internal_labels[1], 1).replace('--', internal_labels[3]+internal_labels[2], 1)[::-1]
        f = '[31]'
    if diagram == '+|+--':
        term_amplitude = self.labels.replace_near('+|--', amplitudes, [internal_labels[0], internal_labels[2]+internal_labels[3]])
        amp = term_amplitude.split('|')
        term_amplitude = amp[0] + '|' + amp[1].replace('+', internal_labels[1], 1)
        interchange = not interchange
        f = '[32]'
    if diagram == '+--|+':
        term_amplitude = self.labels.replace_near('--|+', amplitudes, [internal_labels[3]+internal_labels[2], internal_labels[1]])
        amp = term_amplitude.split('|')
        term_amplitude = amp[0][::-1].replace('+', internal_labels[0], 1)[::-1] + '|' + amp[1]
        interchange = not interchange
        f = '[33]'
    if diagram == '++|--':
        term_amplitude = self.labels.replace_near('++|--', amplitudes, [internal_labels[1]+internal_labels[0], 
                                                                        internal_labels[2]+internal_labels[3]])
        f = '[34]'
    if diagram == '--|++':
        term_amplitude = self.labels.replace_near('--|++', amplitudes, [internal_labels[3]+internal_labels[2], 
                                                                        internal_labels[0]+internal_labels[1]])
        f = '[35]'
    if diagram == '-|++-':
        term_amplitude = self.labels.replace_near('-|++', amplitudes, [internal_labels[2], internal_labels[0]+internal_labels[1]])
        amp = term_amplitude.split('|')
        term_amplitude = amp[0] + '|' + amp[1].replace('-', internal_labels[3], 1)
        interchange = not interchange
        f = '[36]'
    if diagram == '++-|-':
        term_amplitude = self.labels.replace_near('++|-', amplitudes, [internal_labels[1]+internal_labels[0], internal_labels[2]])
        amp = term_amplitude.split('|')
        term_amplitude = amp[0][::-1].replace('-', internal_labels[3], 1)[::-1] + '|' + amp[1]  
        f = '[37]'
    if diagram == '+-|+-':
        term_amplitude = self.labels.replace_near('+|-', amplitudes, [internal_labels[0], internal_labels[3]])
        amp = term_amplitude.split('|')
        term_amplitude = amp[0][::-1].replace('-', internal_labels[2], 1)[::-1] + '|' + amp[1].replace('+', internal_labels[1], 1)
        f = '[38]'
    if diagram == '++|-|-':
        term_amplitude = self.labels.replace_near('-|-', amplitudes[1:], [internal_labels[2], internal_labels[3]])
        term_amplitude = amplitudes[0][::-1].replace('++', internal_labels[1]+internal_labels[0], 1)[::-1] +'|' + term_amplitude
        f = '[44]'
    if diagram == '--|+|+':
        term_amplitude = self.labels.replace_near('--|+', amplitudes[:2], [internal_labels[-1]+internal_labels[-2], internal_labels[0]])
        term_amplitude += '|' + amplitudes[2].replace('+', internal_labels[1], 1)
        f = '[41]'
    if diagram == '+|+-|-':
        term_amplitude =  self.labels.replace_near('+|-', amplitudes[:2], [internal_labels[0], internal_labels[2]])
        term_amplitude = term_amplitude[::-1].replace('+', internal_labels[1], 1)[::-1] + '|' + amplitudes[2].replace('-', internal_labels[3], 1)
        interchange = not interchange
        f = '[47]'
    if diagram == '-|+-|+':
        term_amplitude =  self.labels.replace_near('-|+', amplitudes[:2], [internal_labels[2], internal_labels[0]])
        term_amplitude = term_amplitude[::-1].replace('-', internal_labels[3], 1)[::-1] + '|' + amplitudes[2].replace('+', internal_labels[1], 1)
        interchange = not interchange
        f = '[48]'
    if diagram == '+|-|+-':
        term_amplitude =  self.labels.replace_near('+|-', amplitudes[:2], [internal_labels[0], internal_labels[2]])
        term_amplitude +=  '|' + amplitudes[2].replace('+', internal_labels[1], 1).replace('-', internal_labels[3], 1)
        f = '[45]'
    if diagram == '-|+|+-':
        term_amplitude =  self.labels.replace_near('-|+', amplitudes[:2], [internal_labels[2], internal_labels[0]])
        term_amplitude +=  '|' + amplitudes[2].replace('+', internal_labels[1], 1).replace('-', internal_labels[3], 1)
        f = '[46]'
    if diagram == '-|-|++':
        term_amplitude =  self.labels.replace_near('-|-', amplitudes[:2], [internal_labels[2], internal_labels[3]])
        term_amplitude +=  '|' + amplitudes[2].replace('++', internal_labels[0]+internal_labels[1], 1)
        f = '[42]'
    if diagram == '-|++|-':
        term_amplitude =  self.labels.replace_near('-|+', amplitudes[:2], [internal_labels[2], internal_labels[0]])
        term_amplitude = term_amplitude[::-1].replace('+', internal_labels[1], 1)[::-1] + '|' + amplitudes[2].replace('-', internal_labels[3], 1)
        f = '[43]'
    if diagram == '+|+|--':
        term_amplitude =  self.labels.replace_near('+|+', amplitudes[:2], [internal_labels[0], internal_labels[1]])
        term_amplitude +=  '|' + amplitudes[2].replace('--', internal_labels[2]+internal_labels[3], 1)
        f = '[39]'
    if diagram == '+|--|+':
        term_amplitude = self.labels.replace_near('+|-', amplitudes[:2], [internal_labels[0], internal_labels[2]])
        term_amplitude = term_amplitude[::-1].replace('-', internal_labels[3], 1)[::-1] + '|' + amplitudes[2].replace('+', internal_labels[1], 1)
        f = '[40]'
    if diagram == '+-|-|+':
        term_amplitude = self.labels.replace_near('-|+', amplitudes[1:], [internal_labels[3], internal_labels[1]])
        term_amplitude = amplitudes[0][::-1].replace('-', internal_labels[2], 1).replace('+', internal_labels[0], 1)[::-1] + '|' + term_amplitude
        f = '[50]'
    if diagram == '+-|+|-':
        term_amplitude = self.labels.replace_near('+|-', amplitudes[1:], [internal_labels[1], internal_labels[3]])
        term_amplitude = amplitudes[0][::-1].replace('-', internal_labels[2], 1).replace('+', internal_labels[0], 1)[::-1] + '|' + term_amplitude
        f = '[49]'

    if diagram == '+|+|-|-':
        term_amplitude = amplitudes[0].replace('+',internal_labels[0],1) + '|' + amplitudes[1].replace('+', internal_labels[1],1)
        term_amplitude += '|' + amplitudes[2][::-1].replace('-', internal_labels[-2],1)[::-1] + '|' + amplitudes[3].replace('-',internal_labels[-1],1)
        f = '[51]'
        
    if diagram == '+|-|-|+':
        term_amplitude = self.labels.replace_near('+|-', amplitudes[:2], [internal_labels[0], internal_labels[2]])
        term_amplitude += '|' + self.labels.replace_near('-|+', amplitudes[2:], [internal_labels[3], internal_labels[1]])
        f = '[52]'

    if diagram == '+|-|+|-':
        term_amplitude = self.labels.replace_near('+|-', amplitudes[:2], [internal_labels[0], internal_labels[2]])
        term_amplitude += '|' + self.labels.replace_near('+|-', amplitudes[2:], [internal_labels[1], internal_labels[3]])
        f = '[53]'

    if diagram == '-|-|+|+':
        term_amplitude = self.labels.replace_near('+|+', amplitudes[2:], [internal_labels[0], internal_labels[1]])
        term_amplitude = (amplitudes[0][::-1].replace('-', internal_labels[2], 1)[::-1] + '|' + amplitudes[1][::-1].replace('-', internal_labels[3], 1)[::-1] +
                         '|' + term_amplitude)
        f = '[54]'
    if diagram == '-|+|-|+':
        term_amplitude = self.labels.replace_near('-|+', amplitudes[:2], [internal_labels[2], internal_labels[0]])
        term_amplitude += '|' + self.labels.replace_near('-|+', amplitudes[2:], [internal_labels[3], internal_labels[1]])
        f = '[55]'
        
    if diagram == '-|+|+|-':
        term_amplitude = self.labels.replace_near('-|+', amplitudes[:2], [internal_labels[2], internal_labels[0]])
        term_amplitude += '|' + self.labels.replace_near('+|-', amplitudes[2:], [internal_labels[1], internal_labels[3]])
        f = '[56]'

    term_amplitude = self.labels.replace_all(term_amplitude, '+-')
    bra = ''.join(internal_labels[2:])
    if interchange: bra = bra[::-1]
    ket = ''.join(internal_labels[:2])

    return bra + ket, term_amplitude, f  
