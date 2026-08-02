### Algebraic Evaluation of Coupled-Cluster Diagrams

In _cogus_ coupled-cluster equations are derived from an approach utilising second quantization in a purely algebraic way. An alternative, although equivalent, approach is though diagrammatic methods. Here we will explore this approach, again with some help from Sympy.

THE EXPANSION

The coupled-cluster exponential ansatz requires an expansion to a specified order of the series $e^x$. The exponential series is well known and is $e^x = 1 + x +\frac{1}{2!} x^2 + \frac{1}{3!}x^3 + ... + \frac{1}{n!} x^n$. Coupled-cluster requires an evaluation of the exponential in terms of the cluster amplitude operators $T_n$, for example CCSD requires $e^{(T_1+T_2)}$. The first few often used expansions are

+ SD-singles </br>
$\frac{1}{6}T_1^{3} + \frac{1}{2}T_1^{2} + T_1T_2 + T_1 + T_2 + 1~~~~~~$ </br>
we will see later that the biggest interaction number for a Hamiltonian is +1 so in order to make a singles ie excitation of 1 the smallest vertex allowed is 0. The smallest interaction number of a Hamiltonian is -2 so the largest term cannot have a combined level of greater than 3 ie $T_1^3$ or $T_1 T_2$

+ SD-doubles</br>
$\frac{1}{24}T_1^{4} + \frac{1}{6}T_1^{3} + \frac{1}{2}T_1^{2}T_2 + \frac{1}{2}T_1^{2} + T_1T_2 + T_1 + \frac{1}{2}T_2^{2} + T_2 + 1 ~~~~~~$ </br>
to make a doubles ie 2 the smallest combined level for a term is 1, the largest term that will contract with a -2 Hamiltonian to make a doubles ie 2 is a combined level no greater than 4 ie $T_1^4$ or $T_2^2$

+ SDT-triples</br>
$\frac{1}{6}T_1^{3}T_2 + \frac{1}{2}T_1^{2}T_2 + \frac{1}{2}T_1^{2}T_3 + \frac{1}{2}T_1T_2^{2} + T_1T_2 + T_1T_3 + \frac{1}{2}T_2^{2} + T_2T_3 + T_2 + T_3~~~~~~ $  </br>
to make a triples ie 3 the smallest combined level for a term is 2, additionally $T_1$ and any power of $T_1$ cannot contract to produce a triples diagram having only one interaction vertex, the largest term that will contract with a -2 Hamiltonian to make a triples ie 3 is a combined level no greater than 5 ie $T_3 T_2$, $T_3 T_1^2$ or $T_2 T_1^3$

+ SDTQ-quadruples </br>
$\frac{1}{6}T_1^{3}T_2 + \frac{1}{6}T_1^{3}T_3 + \frac{1}{4}T_1^{2}T_2^{2} + \frac{1}{2}T_1^{2}T_2 + \frac{1}{2}T_1^{2}T_3 + \frac{1}{2}T_1^{2}T_4 + \frac{1}{2}T_1T_2^{2} + T_1T_2T_3 + T_1T_2 + T_1T_3 + T_1T_4 +$
$\frac{1}{6}T_2^{3} + \frac{1}{2}T_2^{2} + T_2T_3 + T_2T_4 + T_2 + \frac{1}{2}T_3^{2} + T_3 + T_4~~~~~~$</br>
to make a quadruple ie 4 the smallest combined level for a term is 3, additionally $T_1$, $T_2$ and any power of $T_1$ cannot contract to produce a quadruples diagram, the largest term that will contract with a -2 Hamiltonian to make a quadruple ie 4 is a combined level no greater than 6 ie $T_4 T_2$, $T_3 T_1^3$ or $T_2 T_1^4$ etc

THE DIAGRAM

We now introduce some diagrammatic notation. This is a typical diagram

![alt text](f00-1.png)

The solid lines at the bottom represent an amplitude operator, in this case the base lines have 4 attached vertical lines each and so represent $T_{2}$ amplitudes, a $T_{1}$ operator will have 2 lines and $T_3$ will have 6 etc. Each pair of lines has one up arrow (+ particle) and one down arrow (- hole). We will denote $T_{1}$ by +\-, $T_{2}$ by '++\--' and $T_{3}$ by '+++\---'. An expansion term will be written with '|' seperating the component operators so $T_{1} T_{2}$ will be '+\-|++\--'. We will develop an algebra of the sign strings or for short s-algebra.

The number of excitation lines (+) for $T_{1} T_{2}$ is 3, if we are considering singles (S) then we expect an excitation of +1 for each term hence we define the interaction number (expected excitation - actual excitation) as 1 - 3 = -2  for this term.

Connected to the interaction vertices in the diagram are the Hamiltonian components (in the diagram example above this is ++\--), these can be


![alt text](f01-1.png)
Since these diagrams interact with the amplitude below them it is the lines below the vertex that are of interest and determine the sign-strings. The interaction number for each diagram is determined as 'number of + lines above vertex - number of + lines below vertex'.These diagrams are
| Symbol |  id  | s-string | interaction |
|:------:|:----:|:--------:|:-----------:| 
|$f_a^c$|pp|+|0|
|$f_i^k$|hh|-|0|
|$f_a^i$|ph|0|+1|
|$f_i^a$|hp|+\-|-1|
|$\langle ij\Vert kl \rangle$|hhhh|++|0|
|$\langle ab\Vert cd \rangle$|pppp|-\-|0|
|$\langle ai\Vert bj \rangle$|phph|+\-|0|
|$\langle ab\Vert ck \rangle$|ppph|-|+1|
|$\langle ak\Vert bc \rangle$|phpp|++\-|-1|
|$\langle ia\Vert kl \rangle$|hphh|-|+1|
|$\langle ij\Vert ka \rangle$|hhhp|+\--|-1|
|$\langle ab\Vert ij \rangle$|pphh|0|+2|
|$\langle ij\Vert ab \rangle$|hhpp|++\--|-2|

If we again consider $T_{1} T_{2}$ which has an _interaction number_ of -2 then the only Hamiltonian elements it can connect to are those which also have an _interaction number_ of -2 ie hhpp. So out task is to compute the _interaction number_ of the term, find the possible compatible Hamiltonian elements, then determine all possible valid combinations that the amplitude operators and the Hamiltonion operator can connect by. For example $T_{1} T_{2}$ can connect to hhpp as follows +|+\--, -|++\- or +\-|+\- - these are the left ($\hat H$) component of the contraction strings. We add the amplitude ($\hat T$) _interaction strings_ to form a complete _contraction string_ as, for example +\-|+\-:+\-|++\--.

Sign of diagram

To determine the sign of a diagram we need to know the number of hole lines (down arrow) or - signs in the $\hat H$ component of the _contraction string_ plus the level of expansion. For $D_{5a}$  +|- , this is 1(minus sign) + 2 (doubles)= 3.
We also need to know the number of loops, (paired external lines or quasi-loop). In the $\hat H$ component of the _contraction string_ add the number of +\- pairs and add to the level of expansion eg $D_{5a}$ is +|- there are 0 + 2 +\- pairs, so for this diagram the loops plus down arrow lines is 3 + 2 = 5 and $(-1)^5 = -1$ so diagram has a -ve sign. There is one special case when the string is ++\--, as this can be written +\-+\- it counts as 2 not 1 loop.

Coefficient of the diagram

To determine the multiplicative factor we need to determine the number of _equivalent internal lines_. Two internal lines are considered equivalent if they connect the same two vertices, going in the same direction. It is clear that only lines attached to the same amplitude can be equivalent and they must connect to the same operator. It is not possible for the 1-body operators to contract in such a way to create equivalent lines. Additionally if two _vertices_ are equivalent then they also contribute a factor of $\frac{1}{2}$. Two vertices are equivalent if they have the same number of line pairs and are connected in equivalent ways to the Hamiltonian operator vertex. The example given in Shavitt and Bartlett is

![f1.png](f1.png)

Here diagrams 1 & 2 have equivalent vertices but 3 does not.

To determine the number of equivalent lines add the number of ++ and -- in the $\hat{H}$ part of the _contraction-string_. So, for example, hhpp connecting to a $T_{1} T_{2}$ vertex can do so as +|+\--, -|++\- and +\-|+\-. The first two of these strings have -- and ++ in the same amplitude respectively and so have a factor of $\frac{1}{2}$, but +\-|+\- does not.

To determine the number of equivalent vertices add the number of pairs of |+|, |-| or |+\-| in the $\hat{H}$ part of the  _contraction-string_. For example in $D_{6a}$ with contraction string +|+ we have 1 pair and so a factor of $\frac{1}{2}$. Diagram $D_{7a}$ has contraction string +|+|-- and so has both equivalent lines and vertices and so a factor of $\frac{1}{4}$. Note only pairs on similar amplitude types count, hence $T_{4a}$ which is $T_{1} T_{2}$ with _contraction-string_ +|+  does not count. The pairs of |+\-| also count as in $D_{3b}$ which is +\-|+\-.

distinct permutations

Shavitt & Bartlett- 'Sum over all distinct permutations $\hat{P}$ of labels of inequivalent external particle lines and of inequivalent external hole lines, including a parity factor $(−1)^{\sigma(\hat{P})}$'. Consider diagram $D_{4a}$ which is $\displaystyle \sum_{c} \langle ab \Vert  cj \rangle t^c_i$. We have the external lines _i_ and _j_ (they are external because they do not contract, that is have paired indices) _split between two elements_ leading to the permutation $\hat{P}(ij)$. In the more complex case of triples consider $T_{1b}$ which is $\displaystyle \sum_{l} \langle lc\Vert jk \rangle t^{ab}_{il}$, here we have external lines (ab)c and (jk)i split between elements. We write the label that appears by itself _i_ and _c_ and the two that appear together ie _jk_ and _ab_ as $\hat{P}(i/jk)\hat{P}(c/ab)$. $\hat{P}(i/jk)$ is defined as 1 - $\hat{P}(ij)$ - $\hat{P}(ik)$. As another example take $T_{2d}$ which is $\displaystyle \sum_{lm} \langle lm\Vert ij \rangle t^{abc}_{lmk}$ - appearing by itself is just _k_ and the pair of external line appearing together are _ij_ giving a permutation of $\hat{P}(k/ij)$. The idea extends to quadruples and beyond, for example in the quadruples $Q_{5a}$ is $\displaystyle \sum_{ef} \langle bc\Vert ef \rangle t^{ae}_{ij} t^{fd}_{kl}$ the external labels are split over three terms giving $\hat{P}(bc/a/d)$ and $\hat{P}(ij/kl)$.

| $\hat P$     |    Permutation    |
|:------------:|:------------------:|
| $\hat P(ab)$ | $\hat 1 - p_{ab}$ |   |
| $\hat P(abc)$ | $\hat 1 - p_{ab} - p_{bc} - p_{ac} + p_{ac}p_{bc} + p_{bc}p_{ac}$ |
| $\hat P(a/bc)$ | $\hat 1 - p_{ab}- p_{ac}$ |
| $\hat P(ab/cd)$| $\hat 1 -p_{ac}-p_{ad}-p_{bc}-p_{bd} + p_{ac}p_{bd}$ |
| $\hat P(abc/d)$| $\hat 1 -p_{ad}-p_{bd}-p_{cd}$ |
| $\hat P(a/bc/d)$ | $\hat 1 - p_{ab}-p_{ac}-p_{ad}-p_{bd}-p_{cd} + p_{ab}p_{cd} + p_{ac}p_{bd} + p_{bd}p_{ad}+p_{cd}p_{ad}+p_{ab}p_{ad}+p_{ac}p_{ad}$|


We can see now why $T_{1}$ alone cannot contribute to the triples and above. For example, the triples has +++ to satisfy and a $T_{1}$ contibutes + meaning we need a ++ Hamiltonian interaction which can only be pphh which has no contraction lines. If we try $T_{1}^{2}$ +\-|+\- this contributes ++ so we need a + which can be ph, ppph or hphh, but ph has no contraction lines and ppph and hphh have only one so cannot contract with the two $T_1$ amplitudes to form a connected diagram. $T_{1} T_{1} T_{1}$ contributes +++ so we need a 0 interaction number Hamiltonian ie pp, hh, hhhh, pppp or phph. These have contraction lines either one or two so again cannot contract with the three amplitude term. Similar analysis applies to the quadruples to show $T_{2}$ cannot contract. In general a $T_{n}$ amplitude can only contribute in diagrams of order less than n+2.

Labelling the diagrams

These are the 'rules' for labelling a cluster diagram, they are not the only ways of assigning labels but are designed to produce results similar to Shavitt & Bartlett. If we can produce a set of rules then we can translate those into coded algorithms.

The 1-body operators are pp, hh, ph and hp which are +, -, 0 and +\- with interaction numbers 0, 0, +1 and -1.

- - -
Notation: we will write $t^{(+)}$ to mean a continuous arbitary sequence of '+' external labels, similarly $t_{(-)}$ will denote a continuous arbitrary sequence of '-' external labels. 'e' and 'f' will denote an internal '+' label and 'm' and 'n' will denote an internal '-' label. $t^{[+)}$ will denote a continuous sequence of '+' external labels skipping one from the last referenced label eg $t^{(+)} t^{e[+)}$ if applied to $T_2$ amplitudes would mean $t^{ab} t^{ed}$, the 'c' label is skipped. We extend the last notation so that $t^{[[+)}$ implies that the the first two available labels are skipped and in general $[$ will be used to indicate that one should skip a label. The labels that have been skipped should be inserted where a ] occurs. If a sequence of labels is not of arbitrary length then a string of length 'n' is denoted $t^{(+)^n}$. Note the algorithms always use m,n,e and f for internal labels but for say doubles we can start with k and d for our labels as only i,j and a,b are being used for external labels.
- - -
1-body Hamiltonian elements
- - -
pp(+) with an interaction number of zero and a single interaction line can contract with only one amplitude as  in the following diagrams

| S   |   D   | T | Q |
|:---------|:----|:----|:----|
| $T_1~~~~~S_{3a}~~~~~t^c_i f_{ac}~~~~~~~~~~$| $T_2~~~~~D_{2a}~~~~~t^{ac}_{ij} f_{bc}~~~~~~~~~~$ | $T_3~~~~~T_{2a}~~~~~t^{abd}_{ijk} f_{cd}~~~~~~~~~~$ | $T_4~~~~~Q_{2a}~~~~~t^{abce}_{ijkl} f_{de}$ |

The above are the label assignments from Shavitt & Bartlett, the order of diagrams is arbitrary so the labelling is not unique.

The pp diagrams can be represented as $$\large{\boldsymbol{t^{(+)e}_{(-)} f_{(+)e}}}~~~~~a.1$$

Example Diagram $T_{2a}$: First we write out the signs needing labels +++\---|++ now assign d instead of e in a.1 to give +$+^d$---|$+^d$. Now working from the left the (+) will be a sequence of two external '+' labels giving $^{abd}$---|+$^d$. Next the (-) will be a sequence of three '-' external labels $^{abdijk}$|+$^d$ and finally the (+) on the operator continues the a,b sequence and so c giving labelling $^{abdijk}|^{cd}$ .
- - -
hh(-) is similar to pp it contracts in with the same ampliudes

| S   |   D   | T | Q |
|:---------|:----|:----|:----|
| $T_1~~~~~S_{3b}~~~~~t^a_k f_{ki}~~~~~~~~~~$| $T_2~~~~~D_{2b}~~~~~t^{ab}_{ik} f_{kj}~~~~~~~~~~$ | $T_3~~~~~T_{2b}~~~~~t^{abc}_{ijl} f_{lk}~~~~~~~~~~$ | $T_4~~~~~Q_{2b}~~~~~t^{abcd}_{ijkm} f_{ml}$ |

The hh diagrams can be represented as $$\large{\boldsymbol{t^{(+)}_{(-)m} f_{m(-)}}}~~~~~a.2$$

Example Diagram $T_{2b}$: First the signs needing labels +++\---|-- now assign $l$  instead of m in a.2 to give +++\--$^l$|$^l$- . Now working from the left the (+) will be a sequence of three external '+' labels giving $^{abc}$--$^l$|$^l$- .  Next the (-) will be a sequence of two '-' external labels giving $^{abcijl}|^l-$ and finally the (-) on the operator continues the i,j sequence and so is k giving $^{abcijl}|^{lk}$
- - -
ph(0) can only contract with $T_0 = 1$ in the singles where we write $f^a_i$

| S |
|:------|
| $f_{ai}$ |

- - -
hp(+\-) with interaction number -1 can contract with

| S  | D | T| Q |
|:-------|:------|:-----|:------|
| $T_2~~~~~S_{2a}~~~~~t^{ac}_{ik} f_{kc}~~~~~~~~~~$ | $T_1 T_2~~~~~D_{5a}~~~~~t^c_i t^{ab}_{kj} f_{kc}~~~~~~~~~~$ | $T_2 T_2~~~~~T_{3a}~~~~~t^{ad}_{ij} t^{bc}_{lk} f_{ld}~~~~~~~~~~$ | $T_1 T_4~~~~~Q_{4a}~~~~~t^e_i t^{abcd}_{mjkl} f_{me}~~~~~~~~~~$ |
|   | $T_1 T_2~~~~~D_{5b}~~~~~t^a_k t^{cb}_{ij} f_{kc}~~~~~~~~~~$ | $T_1 T_3~~~~~T_{6g}~~~~~t^d_i t^{abc}_{ljk} f_{ld}~~~~~~~~~~$| $T_1 T_4~~~~~Q_{4b}~~~~~t^a_m t^{ebcd}_{ijkl} f_{me}~~~~~~~~~~$|
|  |  | $T_1 T_3~~~~~T_{6h}~~~~~t^a_l t^{dbc}_{ijk} f_{ld}~~~~~~~~~~$ | $T_2 T_3~~~~~Q_{6a}~~~~~t^{ae}_{ij} t^{bcd}_{mkl} f_{me}~~~~~~~~~~$|
| | | | $T_2 T_3~~~~~Q_{6b}~~~~~t^{ab}_{im} t^{ecd}_{jkl} f_{me}$|

The only time hp can  contract with a single amplitude is in the singles where it can can contract with $T_{\text{2}}$. In all higher expansions with an interaction number of -1 it needs an amplitude one greater than the expansion level eg in triples it needs ++++\---- which cannot appear as a single amplitude in the triples. For contractions with two amplitudes we have diagrams like $D_{5a}$, $T_{3a}$ and $Q_{4a}$

![f2-3.png](f2-3.png)

Note that the internal labels will always appear on adjacent amplitudes.These diagrams can be represented as

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{(+)}_{m(-)}f_{me}}}~~~~~a.3$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{e(+)}_{(-)} f_{me}}}~~~~~a.4$$

The other case is when the Hamiltonian contracts with just one amplitude

$$\large{\boldsymbol{t^{(+)e}_{(-)m} f_{me}}}~~~~~a.5$$

Example Diagram $T_{3a}$: This is ++\--|++\--|+\- so assign d and l to the operator which impies using a.3 +$^d$--|++$^l$-|$^{ld}$ . For the first amplitude the (+) requires one label and the (-) will require two labels taken sequentially $^{adij}$|++$^l$-|$^{dl}$. For the second amplitude (+) will require two labels and the (-) one  $^{adij}$|$^{bclk}$|$^{dl}$.

Example Diagram $Q_{6b}$: this is ++\--|+++\---|+\- so assign m and e to the operator which implies from a.4 ++\-$^m$|$^e$++\---|$^{em}$ For the first amplitude the (+) requires two labels and the (-) one $^{abim}$|$^e$++\---|$^{em}$ . For the second amplitude the (+) will require two labels and the (-) three $^{abim}$|$^{ecdjkl}$|$^{em}$ .

Example Diagram $S_{2a}$: Signs to be labelled are ++\--|+\- assign c and k to the operator ++\--|$^{ck}$ which from a.5 means the last labels on the amplitude must be +$^c$-$^k$|$^{ck}$. Now the (+) will require one '+' external label and (-) will required one '-' external label $^{acik}$|$^{ck}$ 


Note that if the two amplitudes are of the same order a3 and a.4 are equivalent. Note also that hp can contract with at most two amplitude operators.

- - -
2-body Hamiltonian elements
- - -
ppph(+) This element has an interaction number of +1 so cannot contract in the singles. It can only contract with a one amplitude. The diagram for this element is

![f3.png](f3.png)

The 2-body Hamiltonian is labelled $\langle$ $node _{1}^{out}$ $node_2^{out}\Vert$ $node_1^{in}$ $node_2^{in} \rangle$ which is $\langle ab\Vert  \boldsymbol{c}i \rangle$.

| S | D | T | Q |
|:---------------|:--------------------------|:------------------|:-----------------|
|$$~~~~~~~~~$$ | $$T_1~~~~~D_{4a}~~~~~t^c_i \langle ab\Vert cj \rangle~~~~~~~~~~$$ | $$T_2~~~~~T_{1a}~~~~~t^{ad}_{ij} \langle bc\Vert dk \rangle~~~~~~~~~~~~$$ | $$T_3~~~~~Q_{1a}~~~~~t^{abe}_{ijk} \langle cd\Vert el \rangle$$ |

Our representation is $$\large{\boldsymbol{t^{(+)e}_{(-)} ~~{\langle (+)\Vert e(-) \rangle}}}~~~~~a.6$$

Example, Diagram $Q_{1a}$: this is +++\---|+++\-,the + of the operator is assigned e then in accordance with a.6 we label ++$^e$---|++$^e$-. Now the (+) in the amplitude requires two labels and the (-) requires three all taken sequentially $^{abeijk}$|++$^e$-, the bra requires two more continuous '+' labels c and d whilest the ket requires the assigned internal label e and a continuous '-' label l' giving $^{abeijk}$|$\langle$ $^{cd}$ $\Vert$ $^{el}$ $\rangle$ 
- - -
hphh(-) This element has an interaction number of +1 and there are no single amplitude terms in the singles that require a +1 interaction. It can only contract with one amplitude. Its diagram is

![f4.png](f4.png)

| S | D | T | Q |
|:---------------|:--------------------------|:------------------|:-----------------|
|$$~~~~~~~~~$$ | $$T_1~~~~~D_{4b}~~~~~t^a_k \langle kb\Vert ij \rangle~~~~~~~~~~$$ | $$T_2~~~~~T_{1b}~~~~~t^{ab}_{il} \langle lc\Vert jk \rangle~~~~~~~~~~~~$$ | $$T_3~~~~~Q_{1b}~~~~~t^{abc}_{ijm} \langle md\Vert kl \rangle$$ |

Our representation is $$\large{\boldsymbol{t^{(+)}_{(-)m} ~~\langle m(+)\Vert (-) \rangle}}~~~~~a.7$$

Example, Diagram $Q_{1b}$: this is +++\---|-\+\--, the first - of the operator is assigned m and this infers from a.7 that +++\--$^m$|$^m$+\--, next the (-) in the amplitude requires two labels and the (+) three $^{abcijm}$|$^m$+\--. Finally the bra requires a continuous '+' label d and the ket requires two continuous '-' labels k and l giving $^{abcijm}|\langle ^{md} \Vert ^{kl} \rangle$.


- - -
++ (hhhh) for this to contract in a singles it would have to be $T_{1}$ as hhhh  interaction number is zero but the operator and the amplitude $T_{1}$ are incompatible (there is no - in the Hamiltonian). The diagram is

![f12.png](f12.png)

| S | D | T | Q |
|:---------------|:--------------------------|:------------------|:-----------------|               
|$$~~~~~~~~~$$ | $$T_2~~~~~~~D_{2c}~~~~~t^{cd}_{ij}  \langle ab\Vert cd \rangle~~~~~~~~~~$$ | $$T_3~~~~~~~T_{2c}~~~~~t^{dec}_{ijk} \langle ab\Vert de \rangle~~~~~~~~~~$$ |  $$T_4~~~~~~Q_{2c}~~~~t^{efcd}_{ijkl} \langle ab\Vert ef \rangle$$|
|$$~~~~~~~~~$$ | $$T_1 T_1~~~~~D_{6a}~~~~~t^c_i t^d_j \langle ab\Vert cd \rangle~~~~~~~~~~$$ | $$T_1 T_2~~~~~T_{4a}~~~~~t^d_i t^{ec}_{jk} \langle ab\Vert de \rangle~~~~~~~~~~$$  |  $$T_2 T_2~~~~~Q_{5a}~~~~~t^{ae}_{ij} t^{fd}_{kl} \langle bc\Vert ef \rangle$$|

The diagrams $D_{2c}$ and $Q_{5a}$ are 

![f5.png](f5.png)

Noting that the internal lines are adjacent we may propose $$\large{\boldsymbol{t^{ef[[+)}_{(-)} ~~\langle ]]\Vert ef\rangle}}~~~~~a.8$$

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{f[[+)}_{(-)} ~~{\langle ]]\Vert  ef\rangle}}}~~~~~a.9$$

Examples
  Diagram $Q_{2c}$ the sign string for this is ++++\----|++++, we first assign e and f to the operator as in a.8 to get $^{ef}$++\----|++$^{ef}$ . Next we assign two continuous + labels but as there are two [[ we skip to c and d, then applying 3 continuous - labels to give $^{efcdijkl}$|++$^{ef}$. Finally the skipped labels a and b are applied to the bra giving $^{efcdijkl}$|$\langle ^{cd} \Vert ^{ef} \rangle$

For diagram $Q_{5a}$ this is +|+ contracted with ++\--|++\--, assign $^{ef}$ to the operator -> external labels are assigned continuously to the first amplitude in this case $^a$+\--|++\-- -> the first internal is assigned and continuous '-' externals as $^{aeij}$|++\-- -> the second internal is added to the second amplitude followed by continuous '+' external labels skipping the first that are two available $^{aeij}$|$^{fd}$-- -> continuous '-' external labels are assigned to the second amplitude $^{aeij}$|$^{fdkl}$ -> the two skipped external labels are assigned to the bra $\langle bc|$ -> the two internal labels are assigned to the ket $|ef \rangle$.
- - - - - - 
-- (pppp) this has the same interaction number as hhhh and so contracts with the same expansion terms. It's labelling is similar to hhhh but with bra and ket definitions reversed for the Hamiltonian term. 

| S | D | T | Q |
|:---------------|:--------------------------|:------------------|:-----------------|               
|$$~~~~~~~~~$$ | $$T_2~~~~~~~D_{2d}~~~~~t^{ab}_{kl}  \langle kl\Vert ij \rangle~~~~~~~~~~$$|$$T_3~~~~~~~T_{2d}~~~~~t^{abc}_{lmk} \langle lm\Vert ij \rangle$$ |  $$T_4~~~~~~Q_{2d}~~~~t^{abcd}_{mnkl} \langle mn\Vert ij \rangle$$|
|$$~~~~~~~~~$$ | $$T_1 T_1~~~~~D_{6b}~~~~~t^a_k t^b_l \langle kl\Vert ij \rangle~~~~~~~~~~$$ | $$T_1 T_2~~~~~T_{4b}~~~~~t^a_l t^{bc}_{mk} \langle lm\Vert ij \rangle$$  |  $$T_2 T_2~~~~~Q_{5b}~~~~~t^{ab}_{im} t^{cd}_{nl} \langle mn\Vert jk \rangle$$|

The diagrams $D_{2d}$ and $Q_{5b}$ are ordered

![f6.png](f6.png)

we can propose
$$\large{\boldsymbol{t^{(+)}_{mn[[-)} ~~\langle mn\Vert ~~]]~~ \rangle}}~~~~~a.10$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{(+)}_{n[[-)} ~~\langle mn\Vert ~~]]~~ \rangle}}~~~~~a.11$$

Examples
 Diagram $Q_{2d}$ this is -- contracted with ++++\---- so we use a.10, assign $^{mn}$ to the operator -> assign continuous '+' labels to the amplitude $^{abcd}$---- -> assign continuous '-' internal labels $^{abcdmn}$-- -> assign continuous '-' external labels skipping the first two available $^{abcdmnkl}$ -> the bra is the internal labels $\langle ^{mn}|$ -> the ket are the two skipped external '-' labels $|^{ij} \rangle$,

 Diagram $Q_{5b}$ this is -|- contracted with ++\--|++\-- so we use a.11, assign $^{mn}$ to the operator -> assign continuous '+' external labels to the  amplitudes $^{ab}$--|$^{cd}$-- -> to the first amplitude assign continuous '-' external labels except for last position which is reserved for m $^{abim}$|$^{cd}$-- -> to the first '-' in the second amplitude assign the reserved label n  $^{abim}$|$^{cdn}$-  -> assign to remaining '-' external labels on second amplitude continuous labels skipping the first two available $^{abim}|^{cdnl}$ -> the bra is the internal labels $\langle ^{mn}|$ -> the ket is the two skipped labels $|^{jk} \rangle$.

- - -
+\- (phph) has an interaction number of zero and so the same as hhhh and pppp. It connects with

| S | D | T | Q |
|:---------------|:--------------------------|:------------------|:-----------------|     
|$$T_1~~~~~~~S_{3c}~~~~~t^c_k \langle ak\Vert ic \rangle~~~~~$$|$$~~T_2~~~~~~D_{2e}~~~~~t^{ac}_{ik} \langle kb\Vert cj \rangle~~~~~$$| $$~~~~~T_3~~~~~~~T_{2e}~~~~~t^{dbc}_{ljk} \langle al\Vert id \rangle~~~~~$$  | $$T_4~~~~~~Q_{2e}~~~~~t^{ebcd}_{imkl} \langle am\Vert ej \rangle$$ |
|   |  $$T_1 T_1~~~~~D_{6c}~~~~~t^c_i t^a_k \langle kb\Vert cj \rangle~~~~~$$|$$~~~~T_1 T_2~~~~~T_{4c}~~~~~t^d_j t^{bc}_{lk} \langle al\Vert id \rangle~~~~~$$  | $$~~~T_1 T_3~~~~~Q_{3c}~~~~~t^e_j t^{bcd}_{mkl} \langle am\Vert ie \rangle~~~~~ $$  |
|  |  |  $$T_1 T_2~~~~~T_{4d}~~~~~t^b_l t^{dc}_{jk} \langle al\Vert id \rangle$$| $$T_1 T_3~~~~~Q_{3d}~~~~~t^b_m t^{ecd}_{jkl} \langle am\Vert ie \rangle $$|
| |  |   | $$T_2 T_2~~~~~Q_{5c}~~~~~t^{ae}_{ij} t^{bd}_{ml} \langle mc\Vert ek \rangle $$|


Diagrams $S_{3c}$, $D_{2e}$, and $T_{2e}$ as 

![f7.png](f7.png)

For the case where phph contracts with only one amplitude we can propose $$\large{\boldsymbol{t^{e[+)}_{m[-)} \langle ~~]^+m\Vert ~~]^-e \rangle}  }~~~~~a.12$$
Examples, Diagram $T_{2e}$ this is +\- contracted to +++\---, assign $^{dl}$ to the operator -> assign the '+' internal label and continuous '+' external labels skipping the first one $^{dbc}$----> assign the '-' internal label and continuous '-' external labels again skipping the first available one $^{dbcljk}$-> the bra is the skipped external '+' label with the '-' internal label $\langle ^{al}|$ -> the ket is the skipped '-' external label and the '+' internal label $|^{id} \rangle$.

Diagram $D_{2e}$ this is +\- contracted with ++\--, assign $^{ck}$ to the operator -> assign the '+' internal label and continuous '+' external labels skipping the first one $^{cb}$-- -> assign the '-' internal label and continuous '-' external labels skipping the first one  $^{cbkj}$ -> the bra is $\langle ^{ak}|$ -> the ket is $|^{ic} \rangle$ _We note that the full expression from Shavitt & Bartlett is $\hat{P}(ij|ab)~t^{ac}_{ik} \langle kb\Vert cj \rangle$ which we can write $\hat{P}(ij|ab)~ t^{bc}_{jk} \langle ka\Vert ci \rangle$ or  $\hat{P}(ij|ab) ~t^{cb}_{kj} \langle ka\Vert ci \rangle$ or $\hat{P}(ij|ab)~ t^{cb}_{kj} \langle ak\Vert ic \rangle$ which is the expression we get._

Diagrams $T_{4c}$ and $Q_{5c}$

![f8.png](f8.png)

We may propose $$\large(\boldsymbol{t^{(+)e}_{(-)} t^{(+)^1[+)}_{m[-)}~~{\langle~ ]^+m~\Vert ~]^-e~ \rangle}}~~~~~a.13$$

and $$\large{\boldsymbol{t^{(+)}_{(-)m} t^{e[+)}_{[-)}~~\langle ~m]^+~\Vert ]~^-e~ \rangle}}~~~~~a.14$$

Diagram $Q_{5c}$: using a.13 we have +|- onto ++\--|++\-- so assign to the operator $^{em}$ -> assign '+' external labels to the first amplitude except the last position which is assigned the internal '+' amplitude $^{ae}$--|++\-- -> assign continuous '-' external labels to the first amplitude $^{aeij}$|++\-- -> assign one continuous '+' external labels to the second amplitude then skipping the next available label $^{aeij}$|$^{bd}$-- -> assign internal '-' labels and continuous '-' external labels skipping the first available $^{aeij}$|$^{cdml}$ -> the bra is $\langle ^{cm}|$ -> the ket is $|^{ke} \rangle$. The labeling from the $Q_{5c}$ diagram as labeled in the diagram is $t^{ae}_{ij}~t^{bd}_{ml}~\langle ek\Vert mc \rangle$ which when the indices in both bra and ket are swapped is equivalent to that of a.13.

Examples: Diagram $T_{4d}$: using a.14 this is -|+ onto +\-|++\-- so assign to the operator $^{dl}$ -> assign continuous '+' external labels to all positions in the first amplitude  $^a$-|++\-- -> assign continuous '-' external labels to the first amplitude except for the last which is assigned the '-' internal label $^{al}$|++\-- -> assign the internal '+' label to the first position and assign continuous '+' external labels to the second amplitude skipping the first available label $^{al}$|$^{dc}$-- -> assign continuous '-' external labels skipping the first available $^{al}$|$^{dcjk}$ -> the bra is constructed from the skipped '+' external label and the '-' internal label $\langle ^{lb}|$ -> the ket is constructed from the skipped '-' external label and the '+' internal label $| ^{id} \rangle$.
the '+' internal label 

- - -
++\-(phpp) this has an interaction number of -1 and can contract with up to three vertices. It's diagram is

![f9.png](f9.png)

| S | D | T | Q |
|:---------------|:--------------------------|:------------------|:-----------------|     
|$$~~T_2~~~~~S_{2b}~~~~~t^{cd}_{ik} \langle ak\Vert cd \rangle~~~~~$$ |$$T_1 T_2~~~~~D_{5c}~~~~~t^c_i t^{db}_{kj} \langle ak\Vert cd \rangle~~~~~$$ |$$~~~~~T_1 T_3~~~~~T_{6c}~~~~~t^d_i t^{ebc}_{ljk} \langle al\Vert de \rangle~~~~~$$ |$$T_1 T_1 T_3~~~~~Q_{10a}~~~~~t^e_i t^f_j t^{bcd}_{mkl} \langle am\Vert ef \rangle$$ |
|$$T_1 T_1~~~~~S_{5b}~~~~~t^c_i t^d_k \langle ak\Vert cd \rangle~~~~~$$ |$$~~~~~T_1^3~~~~~D_{8a}~~~~~t^c_i t^a_k t^d_j \langle kb\Vert cd \rangle~~~~~$$ |$$T_2 T_2~~~~~T_{3b}~~~~~t^{ad}_{il}t^{ec}_{jk}\langle lb\Vert de \rangle$$ | |
|  |   | $$T_2 T_2~~~~~T_{3d}~~~~~t^{ab}_{il} t^{de}_{jk} \langle lc\Vert de \rangle$$| |

The situation with 3 interaction lines is more complex. There is only 1 diagram in which phpp can act on a single amplitude and that is $S_{2b}$. We propose $$\large{\boldsymbol{t^{ef}_{m(-)} ~~~~\langle ma\Vert ef \rangle}}~~~~~a.15$$

Example Diagram $S_{2b}$: this is ++\- contracted with ++\--, assign to to the operator labels $^{cdk}$ -> assign '+' internal labels and '-' internal labels continuously to the amplitude  $^{cdk}$- -> assign '-' external labels to the amplitude  $^{cdki}$-> the bra is $\langle ^{ka}|$ -> the ket is $|^{cd} \rangle$,

When acting on 2 amplitudes there are four possible combination +\-|+, +|+\-, ++|- and -|++ leading to

$$\large{\boldsymbol{t^{(+)[+)^1 e}_{(-)m} t^{f(+)}_{(-)} ~~\langle m]^+~\Vert ef \rangle}}~~~~~a.16$$

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{f[+)}_{m(-)} ~~~\langle m]^+~\Vert ef \rangle}}~~~~~a.17$$

$$\large{\boldsymbol{t^{(+)ef}_{(-)} t^{[+)}_{m(-)} ~~\langle ]^+m\Vert ef \rangle}}~~~~~a.18$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{ef[+)}_{(-)} ~~\langle m]^+~\Vert ef \rangle}}~~~~~a.19$$

Example Diagram $T_{3b}$ is +\-|+ on a ++\--|++\-- and we can use a.16, assign $^{del}$ labels to the operator -> assign required continuous '+' external labels to first amplitude $^a$+\--|++\-- -> the $^{[+)^1}$ means we skip a label and add '+' string of length one, but it is not required in this case however the skipped label is noted -> assign the first '+' internal label to the last position of the first amplitude $^{ad}$--|++\-- -> assign '-' external labels in sequence to all but the last position which is reserved for the '-' internal label $^{adil}$|++\-- -> assign second '+' external label to second amplitude followed by continuous '+' external labels (remember we have skipped one) $^{adil}$|$^{ec}$-- -> assign '-' external labels continuously $^{adil}|^{ecjk}$ -> the bra is the '-' internal label and the skipped external '+' label $\langle ^{lb}|$ -> the ket is the internal '+' labels $|^{de} \rangle$.

Example Diagram $T_{6c}$ is +|+\- contracted with +\-|+++\--- and so we will use a.17, assign labels to the operator $^{del}$ -> in the first amplitude as the first internal'+' goes in the last place there are no external labels to assign $^d$-|+++\--- -> assign continuous '-' external labels to the first amplitude $^{di}$|+++\--- ->assign second internal '+' labels to the first position of the second amplitude $^{di}$|$^e$++\--- followed by continuous '+' external labels skipping the first available $^{di}$|$^{ebc}$--- -> assign '-' internal label to second amplitude followed by continuous '-' external labels $^{di}|^{ebcljk}$ -> the bra is $\langle~^{la}$ -> the ket is $|~^{de} \rangle$

Example Diagram $T_{3d}$ this is -|++ onto ++\--|++\-- so using a.19, assign to the operator $^{lde}$ -> assign continuous '+' external labels and continuous '-' external labels except for the last '-' label in the first amplitude $^{abil}$|++\-- -> assign the '-' internal labels to the second amplitude followed by continuous '+' external labels skipping one (there are none to assign in this case but we still skip one) $^{abil}$|$^{dejk}$ -> the bra is $\langle ~^{lc}$ -> the ket is $|~^{de} \rangle$.

When phpp contracts with 3 amplitudes it can only do so in three ways corresponding to -|+|+, +|-|+ or +|+|-. These situations correspond t

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{e(+)}_{(-)} t^{f[+)}_{(-)} ~~\langle m]^+~\Vert ef \rangle}}~~~~~a.20$$

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{(+)}_{m(-)} t^{f[+)}_{(-)} ~~\langle m]^+~\Vert ef \rangle}}~~~~~a.21$$

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{[+)f}_{(-)} t^{(+)}_{m(-)} ~~\langle ]^+~m\Vert ef \rangle}}~~~~~a.22$$

Example $D_{8a}$ is +|-|+ on +\-|+\-|+\-|+\- all the amplitudes are of the same type and we can assign as a.21 $^c$|$^d$|$^k$ and again the - externals as $^{ci}$|$^{ak}$|$^{dj}$. The Hamiltonian is then $\langle~^{ kb}\Vert ~^{cd} \rangle$ since if there had have been a skipped label on the last amplitude it would have been b.

Example $Q_{10a}$ is +|+|- on +\-|+\-|+++\--- so using a.22 we assign internal labels $^e$-|$^f$-|+++$^m$-- -> assign - external labels $^{ei}$|$^{fj}$|+++$^{mkl}$ the first counting amplitude needs no external + so the skipped a on the second amplitude goes to the bra and we label external +'s as $^{ei}$|$^{fj}$|$^{bcdmkl}$, the ket is $^{ef}$ and as the first internal - label was assigned to the second counting amplitude we write $\langle ^{am}~\Vert ^{ef}~ \rangle$

- - -
+\--(hhhp) has an interaction number of -1 and can contract with at most three vertices. It's diagram is

![f10.png](f10.png)

| S | D | T | Q |
|:---------------|:--------------------------|:------------------|:-----------------|     
| $$T_2~~~~~S_{2c}~~~~~t^{ac}_{kl} \langle kl\Vert ic \rangle $$   | $$T_1 T_2~~~~~D_{5d}~~~~~t^a_k t^{cb}_{lj} \langle kl\Vert ic \rangle$$ |$$~~~ T_2^2~~~~~T_{3c}~~~~~t^{ad}_{il} t^{bc}_{mk} \langle lm\Vert  dj \rangle$$ | $$T_2 T_3~~~~~Q_{6j}~~~~~t^{ab}_{mn} t^{ecd}_{ijk} \langle mn\Vert ie \rangle$$|
|  $$~~T_1^2~~~~~S_{5c}~~~~~t^a_k t^c_l \langle kl\Vert ic \rangle$$  | $$T_1 T_2~~~~~D_{5f}~~~~~ t^c_i t^{ab}_{kl} \langle kl\Vert cj \rangle$$ |$$~~~T_2^2~~~~~T_{3e}~~~~~t^{ad}_{ij} t^{bc}_{lm} \langle lm\Vert dk \rangle$$| |
|    | $$ T_1 T_2~~~~~D_{5h}~~~~~t^c_k t^{ab}_{lj} \langle kl\Vert ci \rangle$$ | $$T_1 T_3~~~~~T_{6f}~~~~~t^d_l t^{abc}_{mjk} \langle lm\Vert di \rangle$$ |  |
|   |  $$~~~~ T_1^3~~~~~~D_{8b}~~~~~t^c_i t^a_k t^b_l \langle kl\Vert cj \rangle$$ | $$~~T_1^2 T_2~~~~~T_{7b}~~~~~t^d_i t^a_l t^{bc}_{mk} \langle lm\Vert dj \rangle$$  |  |

As with phpp this operator can only contract with a one amplitude in the singles ($S_{2c}$) as 

$$\large{\boldsymbol{t^{e(+)}_{mn}} ~~{\langle mn\Vert ei \rangle}}~~~~~a.23$$

Example diagram $S_{2c}$ this is --\+ contracted with ++\-- and using a.23, assigning internal labels to the operator $^{klc}$ -> assign the '+' internal labels to the amplitude with continuous '+' external labels as required $^{ca}$-- -> assign the '-' internal labels to the amplitude $^{cakl}$ -> the bra is the '-' internal amplitudes $\langle ^{kl}~|$ -> the ket is the internal '+' label and the continguous '-' external label $|^{ci}~ \rangle$.

When acting on two amplitudes there are four possible combinations +\-|-, -|+\-, +|-- and --|+ summarised as

$$\large{\boldsymbol{t^{(+)e}_{(-)m} t^{(+)}_{n[-)} ~~\langle mn\Vert ~]^-~e \rangle}}~~~~~a.24$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{e(+)}_{n[-)} ~~\langle mn\Vert ~]^-~e \rangle}}~~~~~a.25$$

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{(+)}_{mn[-)} ~~\langle mn\Vert e]^-~ \rangle}}~~~~~a.26$$

$$\large{\boldsymbol{t^{(+)}_{(-)mn} t^{e(+)}_{[-)} ~~\langle mn\Vert ~]^-~e \rangle}}~~~~~a.27$$

Example diagram $T_{3c}$ is a +\-|- into ++\--|++\-- and using a.24. We assign internal labels $^{dlm}$ to the operator -> assign '+' external labels in order to the first amplitude as required and end with the '+' internal label ${ad}$--|++\-- -> assign continuous '-' external labels as required to the first amplitude assigning the first '-' internal label to the last position $^{adil}$|++\-- -> assign '+' external labels to the second amplitude -> $^{adil}$|$^{bc}$-- -> assign the second '-' internal label to the first position and the '-' external labels skipping the first available one $^{adil}$|$^{bcmk}$ -> the bra is the '-' internal labels $\langle ^{lm}|$ -> the ket is the skipped '-' external label and the '+' internal label $|^{jd} \rangle$, On the face of it there is a sign difference between this expression an Shavitt & Bartlett, however this is because of slight difference in the diagrams resulting in a '-' sign for S&B and a '+' sign for us. In detail the diagrams are shown below with S&B on the left having one more loop than the equivalent diagram on the right which we use


![f11.png](f11.png)

Example diagram $T_{6d}$, this is -|+\- contracted with +\-|+++\--- and we use a.25, assign to the operator labels $^{lmd}$ -> assign continuous '+' external labels to the first amplitude and '-' external labels except for the last position which is the first '-' internal label $^{al}$|+++\--- -> assign the '+' internal label to the second amplitude followed by continuous '+' external labels $^{al}$|$^{dbc}$--- -> assign the second '-' followed by continuous '-' external labels skipping one $^{al}$|$^{dbcmjk}$  -> the bra is the internal '-' labels $\langle ^{lm}|$ -> the ket is the internal '+' label and the skipped external '-' label $|^{id} \rangle$.

Example diagram $Q_{6c}$,this is +|-- contracted with ++\--|+++\--- and we use a.26, assign to the operator labels $^{mne}$ -> assign continuous '+' external labels to the first amplitude except the last label which is assigned the '+' internal label $^{ae}$--|+++\--- -> assign '-' external labels to the first amplitude $^{aeij}$|+++\--- -> assign continuous '+' external labels to the second amplitude $^{aeij}$|$^{bcd}$--- -> assign the two '-' internal labels and then continuous '-' external labels skipping the first available label $^{aeij}$|$^{bcdmnl}$ -> the bra is the internal '-' labels $\langle ^{mn}|$ -> the ket is the internal '+' label and the skipped external -'-' label $|^{ek} \rangle$.

Example diagram $Q_{6j}$, this is --|+ contracted with ++\--|+++\--- and we use a.27, assign to the operator labels $^{mne}$ -> assign continuous '+' external labels to the first amplitude $^{ab}$--|+++\--- -> assign continuous '-' external labels but ending in two internal labels to the first amplitude $^{abmn}$|++\-- -> start the next amplitude '+' labels with the internal and then continuous external labels $^{abmn}$|$^{ecd}$--- -> add continuous external '-' labels skipping one $^{abmn}$|$^{ecdjkl}$ -> the bra is now the internal '-' labels $\langle ^{mn}|$ and the ket is the skipped '-'label and the '+' internal label $| ^{ie} \rangle$.

When hhhp contracts with three amplitudes it can do so as +|-|-, -|+|- and -|-|+. These correspond to

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{(+)}_{m(-)} t^{(+)}_{n[-)} ~~ \langle mn\Vert e]^-~ \rangle}}~~~~~a.28$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{e(+)}_{[-)} t^{(+)}_{n(-)} ~~ \langle mn\Vert ~e]^- \rangle}}~~~~~a.29$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{(+)}_{[-)n} t^{e(+)}_{(-)} ~~ \langle mn\Vert ~]^-e \rangle}}~~~~~a.30$$

Example  diagram $T_{7b}$ is a +|-|- into +\-|+\-|++\-- and we use a.28. We assign internal labels as $^{dlm}$ -> assign '+' external labels in order to the first amplitude except for the last '+' sign which is assiged the '+' internal label $^d$-|+\-|++\-- -> assign external '-' labels to first amplitude $^{di}$|+\-|++\-- -> to the second amplitude assign continuous '+' external labels -> $^{di}$|+$^a$-|++\-- -> to the second amplitude assign the first '-' internal label followed by continuous '-' external labels +$^{di}$|$^{al}$|++\-- -> to the third amplitude assign continuous '+' external labels  $^{di}$|${al}$|$^{bc}$-- -> assign the second '-' internal label followed by continuous '-' external labels skipping the first available label  $^{di}$|${al}$|$^{bcmk}$ -> the bra is the internal '-' labels $\langle ^{lm}|$ -> the ket is the internal '+' label followed by the skipped external '-' label $|^{dj} \rangle$

- - -
(0)pphh has an interaction number of 0 and does not contract with the amplitudes,

- - -
++\--(hhpp) has an interaction number of -2 and can contract with up to four amplitudes. It's diagram is

![f13.png](f13.png)

With an interaction number of -2 it cannot contract with a single amplitude until the triples.

When hhpp contracts with two amplitudes eg

| S | D | T | Q |
|:---------------|:--------------------------|:------------------|:-----------------|     
|$$T_1 T_2~~~~~S_{4a}~~~~~t^c_i t^{ad}_{kl} \langle kl\Vert cd \rangle$$|$$~~~~~T_2^2~~~~~D_{3a}~~~~~t^{cd}_{ij} t^{ab}_{kl} \langle kl\Vert cd \rangle$$ |$$~~~~~T_2 T_3~~~~~~T_{5f}~~~~~t^{de}_{ij} t^{abc}_{lmk} \langle lm\Vert de \rangle$$ |$$~~~~~T_3^2~~~~~Q_{8b}~~~~~t^{aej}_{ijk} t^{bcd}_{mnl} \langle mn\Vert ef \rangle$$ |
|$$T_1 T_2~~~~~S_{4b}~~~~~t^a_k t^{cd}_{il} \langle kl\Vert cd \rangle$$|$$~~~~~T_2^2~~~~~D_{3b}~~~~~t^{ac}_{ik} t^{bd}_{jl} \langle kl\Vert cd \rangle$$  |$$~~~~~~~~T_2 T_3~~~~~~T_{5g}~~~~~t^{ab}_{lm} t^{dec}_{ijk} \langle lm\Vert de \rangle$$ |$$~~~~~T_3^2~~~~~Q_{8c}~~~~~t^{aef}_{imj} t^{bcd}_{nkl} \langle mn\Vert ef \rangle$$ |
|$$~T_1 T_2~~~~~S_{4c}~~~~~t^c_k t^{da}_{li} \langle kl\Vert cd \rangle$$|$$~~~~~T_2^2~~~~~D_{3c}~~~~~t^{dc}_{ik} t^{ab}_{lj} \langle kl\Vert cd \rangle$$  | |$$~~~~~~T_3^2~~~~~Q_{8d}~~~~~t^{abe}_{imn} t^{fcd}_{jkl} \langle mn\Vert ef \rangle$$ |

There are seven possible combinations +|+\--, +\--|+, ++|--, --|++, -|++\-, ++\-|- and +\-|+\- corresponding to

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{f(+)}_{mn(-)} ~~\langle nm\Vert ef \rangle}}~~~~~~a.31$$

$$\large{\boldsymbol{t^{(+)e}_{(-)mn} t^{f(+)}_{(-)} ~~\langle nm\Vert ef \rangle}}~~~~~~a.32$$

$$\large{\boldsymbol{t^{(+)ef}_{(-)} t^{(+)}_{mn(-)} ~~\langle mn\Vert ef \rangle}}~~~~~a.33$$

$$\large{\boldsymbol{t^{(+)}_{(-)mn} t^{ef(+)}_{(-)} ~~\langle mn\Vert ef \rangle}}~~~~~a.34$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{ef(+)}_{n(-)} ~~\langle nm\Vert ef \rangle}}~~~~~~~a.35$$

$$\large{\boldsymbol{t^{(+)ef}_{(-)n} t^{(+)}_{m(-)} ~~\langle mn\Vert ef \rangle}}~~~~~~~a.36$$

$$\large{\boldsymbol{t^{(+)e}_{(-)m} t^{f(+)}_{n(-)} ~~\langle mn\Vert ef \rangle}}~~~~~~~~~a.37$$

Example diagram $T_{5d}$ this +|+\-- contracted with ++\--|+++\--- and we use a.31, we assign internal labels to the operator $^{delm}$ -> to the first amplitude the '+' assignment must begin in an internal so we have $^{adij}$ -> the second amplitude '+' must start with an internal and then continuous externals $^{adij}$|$^{ebc}$--- -> the '-' on the second amplitude must start with two internal '-' and then continuous externals $^{adij}$|$^{ebclmk}-$ -> the bra is then $\langle~^{ml}|$ and the ket $|^{de}~\rangle$.

Example diagram $D_{3c}$ this is ++\-|- contracted with ++\--|++\-- and we use a.36, we assign internal labels to the Hamiltonian operator $^{cdk}$|$^l$ -> to the first amplitude assign $^{cdik}$ -> to the second amplitude assign $^{ablj}$ -> the bra is $\langle ^{lk}|$ -> the ket is $|^{cd} \rangle$. If we check back with Shavitt & Bartlett the expression for diagram $D_{3c}$ is $\langle~kl~ \Vert~cd~\rangle~~t^{dc}_{ik}~t^{ab}_{lj}$ and we note two changes of sign - in the bra and in the superscript on the first amplitude - these cancel giving agreement in approaches.

hhpp can contract with three amplitudes as for example

| S | D | T | Q |
|:---------------|:--------------------------|:------------------|:-----------------|     
|$$T_1^3~~~~~S_{6}~~~~~t^c_i t^a_k t^d_l \langle kl\Vert cd \rangle$$| $$T_1^2 T_2~~~~~D_{7a}~~~~~t^c_i t^d_j t^{ab}_{kl} \langle kl\Vert cd \rangle$$|$$T_1 T_2 T_3~~~~~T_{9c}~~~~~t^d_i t^e_k t^{abc}_{ljm} \langle lm\Vert de \rangle$$|$$T_1 T_2 T_3~~~~~Q_{10c}~~~~~t^e_i t^{ab}_{mn} t^{fcd}_{jkl} \langle mn\Vert ef \rangle$$  |
| | $$T_1^2 T_2~~~~~D_{7c}~~~~~t^c_i t^a_k t^{db}_{lk} \langle kl\Vert cd \rangle$$|$$~~~~~T_1 T_2^2~~~~~T_{8a}~~~~~t^d_l t^{ab}_{im} t^{ec}_{jk} \langle lm\Vert de \rangle$$ | $$~~~T_1^2 T_4~~~~~Q_{11a}~~~~~t^e_m t^f_i t^{abcd}_{njkl} \langle mn\Vert ef \rangle$$ |
| | | |$$T_1 T_2 T_3~~~~~Q_{13f}~~~~~t^b_n t^{ae}_{im} t^{fcd}_{jkl}\langle mn\Vert ef \rangle$$|

There are 12 possible combinations +|+|--, +|--|+, --|+|+, -|-|++, -|++|-, ++|-|-, +|-|+\-, -|+|+\-, +|+\-|-, -|+\-|+, +\-|+|- and +\-|-|+. Note that ++|... and --|... , since our amplitudes are ordered with the lowest order to the left, can start with at least $T_2$ so the minimum interaction number of the term is 3x$T_2$=6. As the Hamiltonian has an interaction number of -2 this means these contractions can only appear at the Q-level and above. 

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{f(+)}_{(-)} t^{(+)}_{mn(-)} ~~\langle mn\Vert ef \rangle}}~~~~~~a.38$$

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{(+)}_{mn(-)} t^{f(+)}_{(-)} ~~\langle mn\Vert ef \rangle}}~~~~~~a.39$$

$$\large{\boldsymbol{t^{(+)}_{(-)mn} t^{e(+)}_{(-)} t^{f(+)}_{(-)} ~~\langle mn \Vert ef \rangle}}~~~~~~a.40$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{(+)}_{n(-)} t^{ef(+)}_{(-)} ~~\langle mn\Vert ef \rangle}}~~~~~~a.41$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{ef(+)}_{(-)} t^{(+)}_{n(-)} ~~\langle mn\Vert ef \rangle}}~~~~~~a.42$$

$$\large{\boldsymbol{t^{(+)ef}_{(-)} t^{(+)}_{(-)m} t^{(+)}_{n(-)} ~~\langle mn\Vert ef \rangle}}~~~~~~a.43$$

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{(+)}_{m(-)} t^{f(+)}_{n(-)} ~~\langle mn\Vert ef \rangle}}~~~~~~~~a.44$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{e(+)}_{(-)} t^{f(+)}_{n(-)} ~~\langle mn\Vert ef \rangle}}~~~~~~~~a.45$$

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{f(+)}_{m(-)} t^{(+)}_{n(-)} ~~\langle nm\Vert ef \rangle}}~~~~~~~~a.46$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{e(+)}_{(-)n} t^{f(+)}_{(-)} ~~\langle nm\Vert ef \rangle}}~~~~~~~~a.47$$

$$\large{\boldsymbol{t^{(+)e}_{(-)m} t^{(+)f}_{(-)} t^{(+)}_{n(-)} ~~\langle mn\Vert ef \rangle}}~~~~~~~~a.48$$

$$\large{\boldsymbol{t^{(+)e}_{(-)m} t^{(+)}_{(-)n} t^{f(+)}_{(-)} ~~\langle mn\Vert ef \rangle}}~~~~~~~~a.49$$

Example diagram $Q_{13f}$ this is -|+\-|+ contracted with +\-|++\--|+++\---, assign internal labels to the operator $^{men}$|$^f$ -> this is a.46 so the first amplitude is $^{am}$ -> the second amplitude is $^{ebin}$ -> and the third amplitude is $^{fcdjkl}$ -> the bra is $\langle ^{nm}|$ -> the ket is $|^{ef} \rangle$. The final result is $t^a_m t^{eb}_{in} t^{fcd}_{jkl} \langle nm~\Vert ef~ \rangle$. The permutations are i/jkl and a/b/cd. We can show the result obtained is equivalent to Shavitt & Bartlett labelling. Interchange a<->b gives $-t^b_m t^{ea}_{in} t^{fcd}_{jkl} \langle nm\Vert ef \rangle$, interchange m<->n $-t^b_n t^{ea}_{im} t^{fcd}_{jkl} \langle mn\Vert ef \rangle$, interchanging superscript on $T_2$ amplitude gives $t^b_n t^{ae}_{im} t^{fcd}_{jkl} \langle mn\Vert ef \rangle$ which is the Shavitt and Bartlett labelling. We introduce a minus sign in a.45 and a.46 by swapping the bra labels, this is because we draw the diagrams as a 'w'-type of +\- where as Shavitt & Bartlett use a 'o'-type of representation - this leads to one less loop and so a change of sign.


With four amplitudes +|+|-|-, +|-|-|+, +|-|+|-, -|-|+|+, -|+|-|+ and -|+|+|-.

$$\large{\boldsymbol{t^{ef(+)}_{mn(-)}  ~~\langle mn\Vert ef \rangle}}~~~~~~~~~~~~~~~~~~~~~~~~~~~~a.50$$
$$\large{\boldsymbol{t^{e(+)}_{(-)} t^{f(+)}_{(-)} t^{(+)}_{(-)m} t^{(+)}_{n(-)} ~~\langle mn\Vert ef \rangle}}~~~~~a.51$$

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{(+)}_{m(-)} t^{(+)}_{(-)n} t^{f(+)}_{(-)} ~~\langle mn\Vert ef \rangle}}~~~~~a.52$$

$$\large{\boldsymbol{t^{(+)e}_{(-)} t^{(+)}_{m(-)} t^{(+)f}_{(-)} t^{(+)}_{n(-)} ~~\langle mn\Vert ef \rangle}}~~~~~a.53$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{(+)}_{(-)n} t^{(+)e}_{(-)} t^{f(+)}_{(-)} ~~\langle mn\Vert ef \rangle}}~~~~~a.54$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{e(+)}_{(-)} t^{(+)}_{(-)n} t^{f(+)}_{(-)} ~~\langle mn\Vert ef \rangle}}~~~~~a.55$$

$$\large{\boldsymbol{t^{(+)}_{(-)m} t^{e(+)}_{(-)} t^{(+)f}_{(-)} t^{(+)}_{n(-)} ~~\langle mn\Vert ef \rangle}}~~~~~a.56$$

Example diagram $T_{10a}$ this is +|-|+|- contracted on +\-|+\-|+\-|++\-- and so we use a.53 -> assign to the operator $^{delm}$ -> the first amplitude is $^{di}$ -> second is $^{al}$ -> the third is $^{ej}$ -> and the last amplitude is $^{bcmk}$ -> bra is $^{lm}|$ and the ket $|^{de}$.

Example diagram $Q_{15c}$ this is -|+|-|+ contracted on ++\--|++\--|+\-|+\- and so we use a.55 -> assign to the operator $^{efmn}$ -> the first amplitude is $^{abim}$ -> second is $^{ecjk}$ -> the third is $^{dn}$ -> and the last amplitude is $^{fl}$ -> bra is $^{mn}|$ and the ket $|^{ef}$.

### EOM Diagrams
  The EOM ansatz has an exponential series similar to the coupled-cluster one but for CCSD singles of the form $$(1 + T_1 + T_2 + \frac{1}{2}T_1^2)R_1 + (1 + T_1)R_2$$
Compare this to the CCSD singles of $$1+T_1+T_2 + \frac{1}{2}T_1T_2 + \frac{1}{6}T_1^3$$
The CCSD series is of order 3 if we consider $T_1$ of order 1, $T_2$ of order 2 etc. The EOM-CCSD series has (maximum) order $T_1^2 R_1$ and $T_1R_2$ which if we consider the $R_n$ amplitudes to be of order n is also of order 3. The CCSD doubles are given by $$1 + T_1 + T_2 + \frac{1}{2}T_1^2 + T_1T_2 + \frac{1}{3}T_1^3 + \frac{1}{2}T_2^2+\frac{1}{2}T_2^2T_1 + \frac{1}{24}T_1^4$$
If we post-multiply by $R_1$ we can retain terms $(1+T_1+T_2+\frac{1}{2}T_1^2 + T_1T_2 + \frac{1}{3}T_1^3)R_1$ and $(1+T_1+T_2 +\frac{1}{2}T_1^2)R_2$.\
Since the $R$ amplitudes are distinct from the $T$ amplitudes a given CCSD diagram can give rise to more than one EOM diagram. We represent the $R$ amplitudes with a double underline and so CCSD diagram $D_{5c}$ spawns two EOM diagram we reference as $d{20}$ and $d{28}$ as below
![image.png](31365ad2-42a2-4608-9ba9-25fb8efb418a.png)

Now both these new diagrams can be labeled by existing algorithms a.17 and a.16. Note in our implementation the $R$ amplitude is always the one on the far right. All of the above applies to the electron-excitation EOM.

#### Ionisation Potential
  In ip EOM we strip an electron typically from the $R$ amplitude. Since the $R$ amplitude in our formulation is always the amplitude to the far right an ip diagram looks like an ordinary (ee) diagram but with an up arrow line deleted from the far right amplitude. If we look at the contraction string for say diagram $D_{5a}$ which is ![image.png](4cb01dbd-578c-4917-bfa8-ca816c6a0d63.png)

then it is +|-. The signs on the Hamiltonian are contracted with the amplitude +\-|++\-- , the - sign on the Hamiltonian cancels with one on the last ($R$) amplitude leaving 2 + signs one of which can be deleted. Thus this diagram can be converted into an ip one, this is not always the case. We can write down the procedure for a diagram to be ip compatible.
1. Write down the degree of the R-amplitude as a sign string eg ++\--
2. Take the last element of the contraction string, this will be the R-amplitude eg +|+\- would be +\-
3. For each sign in the last element of the contraction string cancel a similar sign in the amplitude sign string.
   So +\- would cancel in ++\-- to give +\-
4. If we still have a + in the sign string then the diagram can be made into an ip diagram.

The conversion is then straightforward we simply transform from the einsum labels generated by lablib by the following rules. 
1. Take the labels on the particle indices of the R-amplitude. Take the last active index as the one to freeze. Note the parity changes needed to bring that index to the last position. For eample, $t^{dbelij}$, $b$ is the last (rightmost) active index for triples so this will be the index to freeze. We bring it to canonical position by one swap $t^{deb}$ thus incurring a parity change.
2. If no active particle index occurs on the R-amplitude the diagram cannot produce an ip one.
3. Now delete the frozen index from the R-amplitude and the output tensor. For triples freezing the $b$ leaves '->acijk'. We now see if there are further parities to incur in bringing the output tensor indices to canonical form, which is '->abijk'. Here we must swap c->b incurring a further parity change. 
4. The sign is now adjusted if necessary, in this case the two parity changes give +1 and the sign of the original expression remains unaltered.
5. Finally the permutation is re-calculated based on the new indices.

An example: 
 Starting from the eom-ccsdt-ee diagram given by -np.einsum('mlde,di,el,abcmjk->abcijk', gs[o,o,v,v], ts, ts, rt).
Here the last active index is 'c' which occurs in the last index position so no parity change is incurred. We delete the frozen index giving 'mlde,di,el,abmjk->abijk' so no parity change is incurred from the output tensor string. The sign remains unchanged. The original permutations were P(i/jk) which are retained. The corresponding Hirata TCE symbolic form of this diagram is \
[ + 1.0 - 1.0 * P( p4 p5 h1 h2 h3 => p4 p5 h2 h1 h3 ) - 1.0 * P( p4 p5 h1 h3 h2 => p4 p5 h3 h1 h2 ) ] * Sum ( p7 p8 h9 h10 ) * t ( p7 h1 ) * t ( p8 h9 ) * v ( h10 h9 p8 p7 ) * x ( p4 p5 p6* h10 h2 h3 )\
which we can write as +$\hat(P)(i/jk)~\Sigma_{delm}~t^d_i~t^e_l~\langle~ml~\Vert~ed~\rangle~r^{abmjk}$. So the TCE index string is mled,di,el,abmjk  -> -mlde,di,el,abmjk which is in agreement with our evaluation.

#### Electron Affinity
  In ip EOM we remove a hole typically from the $R$ amplitude. Since the $R$ amplitude in our formulation is always the amplitude to the far right an ea diagram looks like an ordinary (ee) diagram but with a down arrow line deleted from the far right amplitude.  If we look at the contraction string for say diagram $D_{5a}$ again we have +|-. The signs on the Hamiltonian are contracted with the amplitude +\-|++\-- , the - sign on the Hamiltonian cancels with one on the last ($R$) amplitude leaving 1 - sign which can be deleted.  Thus this diagram can be converted into an ea one, this is not always the case. We can write down the procedure for a diagram to be ea compatible.
1. Write down the degree of the R-amplitude as a sign string eg ++\--
2. Take the last element of the contraction string, this will be the R-amplitude eg +|+\- would be +\-
3. For each sign in the last element of the contraction string cancel a similar sign in the amplitude sign string.
   So +\- would cancel in ++\-- to give +\-
4. If we still have a - in the sign string then the diagram can be made into an ea diagram.

The conversion is then straightforward we simply transform from the einsum labels generated by lablib by the following rules. 
1. Take the labels on the hole indices of the R-amplitude. Take the last active index as the one to freeze. Note the parity changes needed to bring that index to the last position. For eample, $t^{abclim}$, $i$ is the last (rightmost) active index for triples so this will be the index to freeze. We bring it to canonical position by one swap $t^{lmi}$ thus incurring a parity change.
2. If no active hole index occurs on the R-amplitude the diagram cannot produce an ea one.
3. Now delete the frozen index from the R-amplitude and the output tensor. For triples freezing the $i$ leaves '->abjk'. We now see if there are further parities to incur in bringing the output tensor indices to canonical form, which is '->abijk'. Here there are none so no further parity change. 
4. The sign is now adjusted if necessary, in the case the parity change gives -1 and the sign of the original expression is altered.
5. Finally the permutation is re-calculated based on the new indices.

An example: 
 Starting from the eom-ccsdt-ee diagram given by -np.einsum('mlde,di,el,abcmjk->abcijk', gs[o,o,v,v], ts, ts, rt).
Here the last active index is 'k' which occurs in the last index position so no parity change is incurred. We delete the frozen index giving 'mlde,di,el,abcmj->abcij' so no parity change is incurred from the output tensor string. The sign remains unchanged. The original permutations were P(i/jk) which are reduced to P(ij). The corresponding Hirata TCE symbolic form of this diagram is \
[ + 1.0 - 1.0 * P( p4 p5 p6 h1 h2 => p4 p5 p6 h2 h1 ) ] * Sum ( p7 p8 h9 h10 ) * t ( p7 h1 ) * t ( p8 h9 ) * v ( h10 h9 p8 p7 ) * x ( p4 p5 p6 h10 h2 h3* )\
which we can write as +$\hat(P)(ij)~\Sigma_{delm}~t^d_i~t^e_l~\langle~ml~\Vert~ed~\rangle~r^{abcmj}$. So the TCE index string is mled,di,el,abmjk  -> -mlde,di,el,abmjk which is in agreement with our evaluation.

SUMMARY\
The steps in determining coupled-cluster amplitudes are then
+ Determine the exponential expansion for the required level of coupled-cluster theory in terms of $T_n$ operators.
+ For each term in the expansion write determine the interaction number and so get the possible Hamiltonians that can contract with the term.
+ Determine all possible permutations of the Hamiltonian sign string that are contractable with the terms sign string.
+ For each contractable operator-amplitude term infer the sign and factor of the diagram that the pair represent.
+ Using the appropriate label algorithm assign labels to the operator-amplitude sign string.
+ Determine the permutation of external labels

As an example consider $T_2 T_4$ contracted with phpp as ++|- at the P level. 
+ the sign strings are ++\--|++++\---- (amplitudes) and ++|- (operator), the interaction number of the term is 2+4=6 and phpp has an interaction number of -1. Giving a total interaction number of 5 which as we're at P level is correct.
+ The number of - signs in the operator sign string is 1 and the level of expansion is 5 giving a sum of 6, there are no +\- pairs in the operator sign string and again the level of expansion is 5. The overall sum is 6+5 so the sign is $(-1)^{11} = -1$
+ there is a ++ in the first amplitude of the operator string contributing a factor of $\frac{1}{2}$. There are no |+| or |-| pairs in the operator amplitude so no equivalent vertices factor.
+ The label algorithm is a.17 or $t^{(+)ef}_{(-)} t^{[+)}_{m(-)} \langle [m\Vert ef \rangle$ giving $t^{fg}_{ij} t^{bcde}_{nklm} \langle an\Vert fg \rangle$
+ the permutations are $\hat{P}(ij/klm) \hat{P}(a/bcde)$
+ we can then write $-\frac{1}{2} \hat{P}(ij/klm) \hat{P}(a/bcde) t^{fg}_{ij} t^{bcde}_{nklm} \langle an\Vert fg \rangle$

The visual representation of the diagram is 

![f14.png](f14.png)


```python

```


[def]: Screenshot%20from%202022-06-18%2008-58-04.png