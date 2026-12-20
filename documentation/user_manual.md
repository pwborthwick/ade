### Classes

| class | file  | location |
|:-----:|:------:|:-----------:|
|expansion | ade | ade |

The __expansion__ class is the main ADE class. It performs the function of 
* evaluating the exponential series in terms of the amplitudes.
* for each term in the series all possible ways in which the Hamiltonian operators can contract with it's amplitudes are found.

These different contractions, represented as sign strings, are the passed to the following class

| class | file  | location |
|:-----:|:------:|:-----------:|
|diagram | ade | ade |

The __diagram__ class is responsible for determining from the sign strings the sign, factor, permutation and labelling for the diagram represented by the sign string. The class collates a record for each diagram which are returned to the _expansion_ class as a dictionary. In order to label the diagrams this class utilises the 

| class | file  | location |
|:-----:|:------:|:-----------:|
|labels | ade | ade |

The __labels__ class  is responsible for determining the valid external and internal labels for a given level of cluster calculation. It also provides so ancillary routines for label handling.

| class | file  | location |
|:-----:|:------:|:-----------:|
|ionisation | ade | ade |

The __ionisation__ class provide conversion of EOM-EE diagrams into IP and EA diagram. Called by expansion when ```eom='ip'``` or ```eom='ea'``` are selected.

| class | file  | location |
|:-----:|:------:|:-----------:|
|code | codegen | code_generation |

The __code__ class produces runnable python code by calling _expansion_ using the Python key from the returned dictionary to assemble subroutines for the requested coupled-cluster method. The permutation symmetries are translated in code by the 

| class | file  | location |
|:-----:|:------:|:-----------:|
|permute | permute | code_generation |

The __permute__ class converts symbolic permutation specifications of the form $\hat{P}(i/jk)$ into python einsum code blocks. It handles $\hat{P}(ab), \hat{P}(abc), \hat{P}(abcd), \hat{P}(a/bd), \hat{P}(a/bcd), \hat{P}(ab/cd)$ type permutations and all their products taken two at a time.

| class | file  | location |
|:-----:|:------:|:-----------:|
|eom | codegen | code_generation |

The __eom__ class performs a similar function to the _code_ class but for generating equation-of-motion subroutines suitable for a Davidson iterative solver.

| class | file  | location |
|:-----:|:------:|:-----------:|
|anti_symmetric | codegen | code_generation |

The __anti-symmetric__ class provides support for the Davidson solver where tensors calculated by the eom subroutines are reduced to vectors for the Davidson solver and the expanded back to tensors for passing back to the eom subroutines. This class also can produce random anti-symmetric tensors of any size which are useful for testing coupled-cluster methods where no specific amplitudes are available.

| class | file  | location |
|:-----:|:------:|:-----------:|
|DIIS | codegen | code_generation |

The __DIIS__ class provides direct inversion of the iterative subspace convergence acceleration for the coupled-cluster computation routines.

| class | file  | location |
|:-----:|:------:|:-----------:|
|tce | tce_decode | code_generation |

The __tce__ class provides translation of Hirata Tensor Contraction Engine symbolic codes in to Python code snippets which can be assembled into subroutines for computing various coupled-cluster and equation-of-motion methods.

| class | file  | location |
|:-----:|:------:|:-----------:|
|validate | validate | integrity |
 
The __validate__ class performs integrity checks of individual diagram code by checking against Shavitt and Bartlett expressions. The class can compare all CCSD, CCSDT and CCSDTQ referenced diagrams using a carbon atom set of amplitudes and Hamiltonians. It uses a different method of calculating the permutation symmetries for the reference code to ADE generated expressions as an extra check.

### Modules

| module | file  | location |
|:-----:|:------:|:-----------:|
| lablib | lablib | ade |

The __lablib__ module provides the diagram labelling algorithms for all possible combinations of the way amplitudes can connect to Hamiltonian operators.

| class | file  | location |
|:-----:|:------:|:-----------:|
|coderun_cluster |coderun_cluster| code_generation |

The __coderun_cluster__ module will run CCD, LCCD, CCSD, LCCSD, CCSDT, CCSDTQ, QCISD, CC3, CCSD(T), CCSDT-1a and CCSDT-2 method. The subroutines for the coupled-cluster methods are generated as needed and not pre-stored. The computed values are compared to reference values taken from the Hirata Lab website.

| class | file  | location |
|:-----:|:------:|:-----------:|
|coderun_eom | coderun_eom | code_generation |

The __coderun_eom__ module will run EOM-CCSD, CCSDT, CCSDTQ - EE, IP, EA. The computed values are compared to those computed using the _tce-decode_ class to produce Python code which was run in plavce of the ADE generated code.

### Files

| class | file  | location |
|:-----:|:------:|:-----------:|
|cluster_signs | cluster_signs.txt | ade |

The __cluster_signs__ file contains contraction sign string for each diagram indexed by their Shavitt and Bartlett reference code. The references are for method CCSD-Q.

 class | file  | location |
|:-----:|:------:|:-----------:|
|eom_signs | eom_signs.txt | ade |

The __eom_signs__ file contains contraction sign string for each equation-of-motion diagram indexed by a reference code. The references are for method EOM-CCSD-Q.

 class | file  | location |
|:-----:|:------:|:-----------:|
|h2o | h2o.npz | code_generation|

The __h2o__ file is a .npz file containing Fock and 2-electron integrals, orbital energies for a converged $H_{2}O$ calculation in a STO-3g basis using a Hirata geometry.

 class | file  | location |
|:-----:|:------:|:-----------:|
|ccsd_amplitudes_hirata |ccsd_amplitudes_hirata | code_generation |

The __amplitudes__ file is a .npz file and contains t1, t2, t3 and t4 amplitudes and a CIS eigensolution compatible with the _ade.npz_ file.

 class | file  | location |
|:-----:|:------:|:-----------:|
|einsum_path | einsum_path.txt | code_generation|

The __einsum_path__ file contains pre-computed entries for 'optimize='einsum_path' optimization which can be used on all coupled-cluster methods.

 class | file  | location |
|:-----:|:------:|:-----------:|
|reference | reference.txt | integrity|

The __reference.txt__ file contains python code snippets for each diagram referenced by Shavitt and Bartlett with the labelling taken from their publication Many-Body Methods in Chemistry and Physics.

 class | file  | location |
|:-----:|:------:|:-----------:|
|c | c.npz | integrity|

The __c.npz__ file contains amplitude, fock and integral data for a single carbon atom (unconverged). It serves as data to compare the evaluation of Shavitt and Bartlett definition with ADE ones.

 class | file  | location |
|:-----:|:------:|:-----------:|
|check | check.txt | integrity|

The file __check.txt__ contains the output of a validate class comparison of Shavitt and Bartlett against ADE diagrams.

### Folder

The __code_files__ folder contains files for all methods ADE is capable of. Each file contains the output of the coderun program for that method and the generated subroutines for the method.

### Usage

#### expansion(level=str, order=str, series=str, eom=str)
* level - a level of coupled-cluster eg 'SD', 'SDT'
* order - the order of the expansion eg 'T', 'Q'
* series - a custom amplitude series eg '1 + T_1 + \frac{1}{2} T_2 + T_1 T_1'
           note that $T_\text{1}^2$ is written $T_1 T_1$ with a space between amplitudes. See _code_ class for examples.
* eom - is a type of equation-of-motion computation. Can be either 'ee', 'ip' or 'ea'

Examples. For CCSD doubles use ```expansion(level='SD', order='D')```, for EOM-CCSDT-EA triples use ```expansion('SDT', 'T', eom='ea')```

#### order_by_reference() class method
You can use the above to ensure the diagrams produced are in Shavitt and Bartlett reference order</br>

```ins = expansion('SD', 'S')```</br>
```ins.order_by_reference()```

#### do_latex() class method
This returns the latex representation of the exponential series used for the method selected.

#### ade class variable
The diagram records are held in a dictionary which is accessed via the __ade__ class variable. As an example to loop through the dictionary use</br>
```for diagram in ins.ade:```</br>
```    print(diagram)```

#### diagrams class variable
This is a dictionary of dictionaries with keys of the form '0200' which represents the $0*t1 + t2*t2 + 0*t3 + 0*t4$ term in the exponential series of the method being considered. The sub-dictionary has keys of the form 'hhhp', that is Hamiltonian operator designations, one for each operator that can contract with the amplitudes of the term. The values of the Hamiltonian keys are a list of the different contractions possible. As an example this is the diagrams variable for a CCD doubles </br>
```{'0200': {'hhpp': ['++|--', '+|+--', '++-|-', '+-|+-']}, '0100': {'pp': ['+'], 'hh': ['-'], 'hhhh': ['++'], 'pppp': ['--'], 'phph': ['+-']}, '0000': {'pphh': '0'}}```

#### ade dictionary keys
* __id__ is of a string of the form '0110(ppph)' where the binary string has a 1 if that amplitude is present in the diagram. So 0110 represents $T_{\text{2}} T_{\text{3}}$. The quantity in the parentheses is the Hamiltonian of the diagram. For EOM diagrams the R amplitude is given in {} as, for example, '0110{1}(ppph)' is diagram with a $R_{\text{2}}$ amplitude.

* __labels__ is a tuple containing the labelling of the Hamiltonian followed by the labelling of the amplitudes. For example, ('jkbc', 'ai', 'el')

* __algorithm__ is a string of the form '[23]' where the number is the algorithm in lablib used to determine the labelling.

* __sign__ is a tuple of the form (-1, [2,3]). The first element is the overall sign of the diagram and the list is the [equivalent lines, equivalent vertices].

* __factor__ is an integer (X) and the multiplicative factor is $(\frac{1}{2})^X$

* __sigma__ is a string representing the internal (summed) labels.

* __permutation__ is a string which can contain up to two instances of a permutation operator of the form $\hat{P}()$

* __latex__ is a string, the latex form of the diagram's tensor representation.

* __code__ is a string, the einsum Python code snippet for the diagram.

* __formula__ is a string, a plain text form of the diagram's tensor representation.

* __reference__ is a string, the Shavitt and Bartlett diagram reference or for EOM diagrams an ADE generated reference. eg 'D_{3b}'.

* __contraction__ is a string, the sign string of the way the Hamiltonian connects to the amplitudes. For example '+\-|+|-'

These classes are located in the _ade_ file.

### Code Generation 
#### code(cluster_type=str, optimize=str)
* cluster_type - is a coupled-cluster method. This can be 'ccd','lccd','ccsd','lccsd','ccsdt','ccsdtq','qcisd',cc3','ccsdt-1a', 'ccsd(t)' and 'ccsdt-2'.
* optimize - determines the form of the ```optimize=``` parameter on the einsum. Options are 'none', 'greedy', 'optimal' and 'einsum_path'. The latter option will load the pre-computed optimal index orders from a file for all levels of cluster. 

Examples. To generate a CCSDT subroutine use ```code('ccsdt', optimize='optimal')```, this will produce a subroutines called cc_e, cc_s, cc_d and cc_t. They require parameters to match eg ```def cc_s(fs, gs, o, v, ts=None, td=None, tt=None, tq=None):```. fs is the fock tensor and gs the 2-electron integrals, o and v are slices ```slice(None, nocc)``` and ```slice(nocc, None)``` and ts, td, tt and tq the cluster amplitudes.

This class is located in the _codegen_ file.

#### eom(eom_type=str, ion=str, optimize=str)
* eom_type - is a coupled-cluster method. This can be'ccsd', 'ccsdt', 'ccsdtq' or 'ccsd2'. The last method 'ccsd2' is better known as eom-mbpt(2), this is an approximation to full eom-ccsd obtained by only retaining terms through second-order.
* ion - dictates whether to run an electron excitation 'ee', an ionisation potential 'ip' or an electron affinity 'ea' calculation.
* optimize - determines the form of the ```optimize=``` parameter on the einsum. Options are 'none', 'greedy' and 'optimal'.

Examples. To generate an EOM-CCSDT-EA subroutine use ```eom('ccsdt', ion='ea', optimize='greedy')```. This will produce for 'ip' and 'ea' a single subroutine called eom_ccsdt_ea. The subroutines require parameters of the form ```def eom_ccsd_ea(fs, gs, o, v, ts=None, td=None, tt=None, tq=None, rs=None, rd=None, rt=None, rq=None):``` which are similar to the coupled-cluster case with the addition of the r-amplitudes. Details of the exact use can be found in __coderun_eom__ with examples of the subroutines produced by codegen's eom in the folder *code_files*.

This class is located in the _codegen_ file.

#### di_eom(eom_type=str, ion=str, optimize=str)
* eom_type - is a coupled-cluster method. This can be'ccsd', 'ccsd(+)', 'ccsdt(-)', 'ccsdt(+L)' or 'ccsdt(+)'. For ccsd (+) denotes inclusion of (4h-2p) for dip and (2h-4p) blocks, (-) denotes omission of those blocks in ccsdt (ie 2h, 3h-1p for dip) and (+L) denotes omission of $T_{2}^{2}$, $T_{1}^{2}T_{2}$ and $T_{1}T_{3}$ terms for ccsdt.
* ion - dictates whether to run an electron excitation 'ee', an ionisation potential 'ip' or an electron affinity 'ea' calculation.
* optimize - determines the form of the ```optimize=``` parameter on the einsum. Options are 'none', 'greedy' and 'optimal'.

Examples. To generate an EOM-CCSDT(2h-4p)-DEA subroutine use ```di_eom('ccsdt(+)', ion='ea', optimize='greedy')```. This will produce for 'ip' and 'ea' a single subroutine called eom_ccsdt(2h-4p)_dea. The subroutines require parameters of the form ```def eom_ccsdt(2h-4p)_dea(fs, gs, o, v, ts=None, td=None, tt=None, tq=None, rs=None, rd=None, rt=None, rq=None):``` which are similar to the coupled-cluster case with the addition of the r-amplitudes. Details of the exact use can be found in __coderun_eom__ with examples of the subroutines produced by codegen's eom in the folder *code_files*.

This class is located in the _codegen_ file.

#### antisymmetrize_by_subspaces(tensor)
* tensor - the numpy array to be anti-symmetrized.

This method of the *anti_symmetric* class automatically groups matching dimensions of a tensor and anti-symmetrises within those specific blocks. Safe for mixed dimensions. This is convenient for generating test tensor for coupled-cluster calculations. We can fabricate a t2 amplitude as</br>
```skew = anti_symmetric(nocc, nvir)```</br>
```t2 = skew.antisymmetrize_by_subspace(np.random.rand(nvir, nvir, nocc, nocc))```

This class is located in the _codegen_ file.

#### tce(symbols=str, verbose=bool, optimize=str)
* symbol - can be either a single string of Hirata TCE symbolic code or a filename of a file containing lines of Hirata TCE symbolic code. The expected format of the code is as supplied in, for example, [Hirata Lab CCSD singles](https://hirata-lab.chemistry.illinois.edu/ccsd_t1.out), that is lines of the form ```[ + 1.0 - 1.0 * P( p3 p4 h2 h1 => p3 p4 h1 h2 ) ] * Sum ( p5 ) * t ( p5 h2 ) * v ( p3 p4 h1 p5 )```.
* verbose - controls the output. ```verbose=False``` will reduce output to just the code.
* optimize - the produced einsum code can have the _optimize_ parameter set using the parameter, values can be 'True', 'greedy' or 'optimal'.

This class will translate the Hirata TCE symbols into Python code.

### Testing and Verification

Care has been taken to ensure the correctness of ADE at every stage. The code and associated permutations produced by the _expansion_ class and detailed in it's class variable _ade_ have been tested by comparing the output for each individual diagram against the formulae given throughout Shavitt and Bartlett. This is performed by the __validate__ class. This is capable of checking all diagrams up to CCSDTQ level, to check CCSDTQ quadruples diagrams use</br>
```q = expansion('SDTQ', 'Q')```</br>
```v = validate(q, rundata='c')```</br>
```v.compare('all')```</br>

This will evaluate all CCSDTQ quadruples diagrams code produced by ADE and compare it with the evaluated reference data from Shavitt & Bartlett. The result is output for each diagram of the form</br>
```  Q_{4f}         -|++         0.000077635652627   0.000077635652627    [19] True```</br>
This is the Shavitt and Bartlett reference for the diagram, the Hamiltonian contraction, the norms of the evaluations, the labelling algorithm used and the result of a ```allclose```.

Individual diagrams can be evaluated using the _evaluate_ method. This method requires data as a .npz file with mandatory keys  'g','f','nele' and the amplitudes, where g are 2-electron integrals, f is Fock matrix, nele are the number of electrons and the amplitude have keys 'ts', 'td' etc. For example to evaluate the diagram D_{2b} we can run</br>
```f = v.evaluate('D_{2b}', 'h2o.npz', type='ade', optimize='optimal')```
* type - can be either 'ade' or 'sb'. 'ade' will use the ADE computed daigram and 'sb' the Shavitt & Bartlett reference formula.
* optimize - can be 'optimal', 'greedy' or 'none'.

This method can be used to evaluate each diagram individually to assess their overall contributions to a coupled-cluster computation. 

The 'proof of the pudding' though is whether ADE produces the reference results for the various coupled-cluster and equation-of-motion methods. To that end we have 2 modules which perform full calculations using ADE throughout.

#### coderun_cluster
This program uses the _h2o.npz_ data file to calculate coupled-cluster corrections for a number of methods. The program works by calling _codegen.code_ to generate python file containing the code to evaluate the method. This code generation by ADE is instantaneous. The resulting python code is then executed by _coderun_cluster_ via an ```exec``` statement. The resulting correction is then compared to reference values taken from the Hirata Labs website. The _coderun_ program uses DIIS from the _codegen.DIIS_ class to accelerate convergence. This is just a test of the results of ADE and so the method to be run is simply hard-coded into the source code at a clearly marked point.

#### coderun_eom
This program uses _h2o.npz_ and _amplitudes.npz_ files to compute the equation-of-motion eigenvalues for a number of methods. The program works by calling _codegen.eom_ to generate python file containing the code to evaluate the method. This code generation by ADE is instantaneous. The resulting python code is then executed by _coderun_eom_ via an ```exec``` statement. The resulting energy eigenvalues are then compared to reference values taken from calculations made using *tce_decode* with data from the Hirata Labs website. The _coderun_ program uses a Davidson solver to target specific roots, vector to tensor and vice verse transformations are performed by the *codegen.anti_symmetric* class. Initial guesses are simple CIS values pre-calculated and stored in _amplitudes.npz_ with Koopman's method. This is just a test of the results of ADE and so the method to be run is simply hard-coded into the source code at a clearly marked point.
