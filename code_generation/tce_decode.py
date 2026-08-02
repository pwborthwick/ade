import re
'''
   Class for decoding Hirata Tensor Contraction Engine symbolic code into
   Python code. Can be run by either passing a TCE symbol line as
   tce('[ + 1.0 ] * Sum ( p5 ) * v ( p3 p4 h1 p5 ) * x ( p5 h2* )') or by
   passing a filename where the file contains lines of TCE symbols. The
   tensors are named - f, g, tn and xn. Occupied and virtual orbitals are
   denoted by slices o and v. The einsum expression can have the 'optimize'
   parameter set by the last keyword and a more explicative output is available
   by setting 'verbose=True'.
'''

class tce(object):

    def __init__(self, symbols, verbose=False, optimize='True'):

        self.verbose = verbose
        if optimize in ['greedy','optimal', 'True']:
            self.optimize = ', optimize=' + {'optimal': "'optimal'", 'greedy': "'greedy'", 'True':'True'}[optimize]
            
        if symbols[0] != '[':
            try:
                f= open(symbols, 'r')
            except FileNotFoundError:
                print("File not found - ", symbols)
            except PermissionError:
                print("Permission denied when accessing - ", symbols)
            except IOError as e:
                print(f"An IO error occurred: {e}")
            
            hirata = f.readlines()
            for n, line in enumerate(hirata):
                self.generate_tce_outputs_block(line)
        else:
            self.generate_tce_outputs_block(symbols)            


    def parse_tce_indices_and_base(self, tce_string):
        """Parses text, builds dynamic mappings, and compiles the base tensor contraction."""

        def parse_base(tce):
            
            group_by_bracket = re.search(r"\[(.*?)\]\s*\*\s*(.*)", tce, re.DOTALL)
            if not group_by_bracket:
                return None
            
            permutation_block = group_by_bracket.group(1).strip()
            base_block = group_by_bracket.group(2).strip()
            
            prefix = re.match(r"^([-+])\s*([0-9.]+)", permutation_block)

            sign_string = prefix.group(1) if prefix else "+"
            sign = -1.0 if sign_string == "-" else 1.0
            factor = float(prefix.group(2)) if prefix else 1.0

            cleaned_block = re.sub(r"^[-+]\s*[0-9.]+", "", permutation_block).strip()
            matches = re.findall(r"([+-])\s*([0-9.]+)\s*\*?\s*P\(\s*([^=]+)=>\s*([^\)]+)\)", cleaned_block)

            return matches, sign, factor, base_block

        def parse_labels(tce, base):
            
            sigma = re.search(r"Sum\s*\(\s*([^\)]+)\s*\)", tce)
            internal_ph = set(sigma.group(1).split()) if sigma else set()
            ph = re.findall(r'\b[ph][0-9]+\b', base)

            external_p = sorted(list(set([idx for idx in ph if idx.startswith('p') and idx not in internal_ph])))
            external_h = sorted(list(set([idx for idx in ph if idx.startswith('h') and idx not in internal_ph])))

            mapping = {}
            passive_p = ['a', 'b', 'c', 'd', 'e', 'f'][len(external_p):]
            passive_h = ['i', 'j', 'k', 'l', 'm', 'n'][len(external_h):]

            p_count, h_count = 0, 0
            for idx in sorted(list(internal_ph)):
                if idx.startswith('p'):
                    mapping[idx] = passive_p[p_count]; p_count += 1
                elif idx.startswith('h'):
                    mapping[idx] = passive_h[h_count]; h_count += 1

            active_p = ['a', 'b', 'c', 'd'][:len(external_p)]
            active_h = ['i', 'j', 'k', 'l'][:len(external_h)]
            
            for idx, name in enumerate(external_p): mapping[name] = active_p[idx]
            for idx, name in enumerate(external_h): mapping[name] = active_h[idx]
            
            outputs  = "".join(active_p) + "".join(active_h)
            
            return [external_p, external_h], mapping, outputs, [active_p, active_h], internal_ph


        def parse_tensors(base, mapping, active_ph, external_ph):

            tensors = re.findall(r"([ftvxy])\s*\(\s*([^\)]+)\s*\)", base)         
            inputs = ["".join([mapping.get(x, x) for x in idxs.split()]) for _, idxs in tensors]

            #adjust for ip
            delete, delete_label, star = [erase for erase in inputs if '*' in erase], '', ''
            if not delete==[]:
                delete = delete[0]
            
                ph = 'p' if 'p' in delete else 'h'
                delete_label = delete[delete.find(ph):delete.find(ph)+2]
                star = [active_ph[{'p':0,'h':1}[ph]][idx] for idx, p in enumerate(external_ph[{'p':0,'h':1}[ph]]) if p == delete_label][0]
                delete_label += '*'        
            tensor_names = [name.replace('v','g') for name, _ in tensors]

            #adjust tensor naming
            for i, tensor in enumerate(tensors):
                if tensor_names[i] in ['t', 'x', 'y']:
                    tensor_names[i] = tensor[0]+str((tensor[1].strip().count(' ')+1)//2)
                if tensor_names[i] in ['f', 'g']:
                    argument_string = '['
                    for ph in inputs[i]:
                        argument_string += 'o,' if ph in ['i', 'j', 'k', 'l', 'm', 'n'] else 'v,'
                    argument_string = argument_string[:-1] + ']'
                    tensor_names[i] += argument_string

            return tensor_names, inputs, [delete_label, star]

        def integrity_check(inputs, star, active_ph, mapping, internal_ph):
            
            def label_count(x):
                return {c: x.count(c) for c in set(x)}

            occurences = label_count(''.join(inputs).replace(star[0],''))
            active_p_star = [occurences[p]==1 for p in active_ph[0] if p != star[1]]
            active_h_star = [occurences[h]==1 for h in active_ph[1] if h != star[1]]
            
            if False in active_p_star: return False, 'Warning invalid count of external particle'
            if False in active_h_star: return False, 'Warning invalid count of external hole'
            
            passive_ph = [occurences[mapping[label]]==2 for label in internal_ph]
            if False in passive_ph: return False, 'Warning unsummed internal label'

            return True, ''

        matches, sign, factor, base_block = parse_base(tce_string)
        external_ph, mapping, outputs, active_ph, internal_ph = parse_labels(tce_string, base_block)
        tensor_names, inputs, star = parse_tensors(base_block, mapping, active_ph, external_ph)

        outputs = outputs.replace(star[1], '')
        
        einsum = f"np.einsum('{','.join(inputs).replace(star[0],'')}->{outputs}', {', '.join(tensor_names)}{self.optimize})"
        if factor != 1.0:
            einsum = f"{factor} * {einsum}"

        b, message = integrity_check(inputs, star, active_ph, mapping, internal_ph)
        if not b:
            print(message)
            exit()
        else:
            return {
                "matches": matches, "sign": sign, "factor": factor,
                "external_p": external_ph[0], "external_h": external_ph[1], "char_p": active_ph[0],
                "char_h": active_ph[1], "label_mapping": mapping, "outputs_subs": outputs,
                "master_einsum": einsum, "star": star[1]
            }

    def generate_tce_outputs_block(self, tce_string):
        """Processes permutations, traces layout parities, and displays the code block."""

        def get_parity(p, canonical):
            arrangement, target = list(p), list(canonical)
            swaps = 0
            for i in range(len(target)):
                if arrangement[i] != target[i]:
                    idx = arrangement.index(target[i], i)
                    arrangement[i], arrangement[idx] = arrangement[idx], arrangement[i]; swaps += 1
            return -1 if swaps % 2 != 0 else 1

        def classify(layouts, chars):
            if len(layouts) <= 1: return ""
            if len(layouts) == 6: return f"P({''.join(chars)})"
            if len(layouts) == 2: return f"P({''.join([c for c in chars if any(lay[chars.index(c)] != c for lay in layouts)])})"
            if len(layouts) == 3 and len(chars) >= 3:
                s_lay = sorted(list(layouts))
                if s_lay == sorted(["".join(chars), "".join(chars[1:]+chars[:1]), "".join(chars[2:]+chars[:2])]): return f"Cyclic_Shift({''.join(chars)})"
                for c in chars:
                    if len({lay.find(c) for lay in layouts}) < 3: return f"P({c}/{''.join([x for x in chars if x != c])})"
            return f"P({''.join(chars)}_custom)"

        def no_permutation(cfg):

            p_par = get_parity(cfg["external_p"], sorted(cfg["external_p"])) if cfg["external_p"] else 1
            h_par = get_parity(cfg["external_h"], sorted(cfg["external_h"])) if cfg["external_h"] else 1
            p_sgn = "+" if (cfg["sign"] * p_par) > 0 else "-"
            h_sgn = "+" if (cfg["sign"] * h_par) > 0 else "-"

            if self.verbose:
                print(f"# =====================================================================")
                print(f"# TCE ALGEBRAIC DECODER METADATA\n# Static linear baseline term.")
                print(f"# Target: {cfg['outputs_subs']}\n# Particles: [{p_sgn}{''.join(cfg['char_p'])}]\n",end='')
                print(f"# Holes:     [{h_sgn}{''.join(cfg['char_h'])}]")
                print(f"# =====================================================================")
                
            prefix = "-" if cfg["sign"] < 0 else ""
            print(f"    residual += {prefix}{cfg['master_einsum']}\n")
            
            return

        tce_string = tce_string.strip()
        if not tce_string.startswith('['):
            tce_string = "[ + 1.0 ] * " + tce_string
            
        cfg = self.parse_tce_indices_and_base(tce_string)
        if not cfg: return "Parsing failed."


        if not cfg["matches"]:
            no_permutation(cfg)
            return 

        unique_p, unique_h = set(), set()
        p_signs, h_signs, einsum_calls = {}, {}, []

        def initial_permutation(cfg):
            
            original_tokens = cfg["matches"][0][2].split()
            f_p = [x for x in original_tokens if x in cfg["external_p"]]
            f_h = [x for x in original_tokens if x in cfg["external_h"]]

            base_p = f_p + [p for p in cfg["external_p"] if p not in f_p]
            base_h = f_h + [h for h in cfg["external_h"] if h not in f_h]

            p_chars_b = ("".join([cfg["char_p"][cfg["external_p"].index(p)]
                              for p in base_p[:len(cfg["external_p"])]]) if cfg["external_p"] else "")
            h_chars_b = ("".join([cfg["char_h"][cfg["external_h"].index(h)]
                              for h in base_h[:len(cfg["external_h"])]]) if cfg["external_h"] else "")

            if p_chars_b:
                unique_p.add(p_chars_b)
                p_signs[p_chars_b] = "+" if (cfg["sign"] * get_parity(base_p[:len(cfg["external_p"])], cfg["external_p"])) > 0 else "-"
            if h_chars_b:
                unique_h.add(h_chars_b)
                h_signs[h_chars_b] = "+" if (cfg["sign"] * get_parity(base_h[:len(cfg["external_h"])], cfg["external_h"])) > 0 else "-"
        
            init_sign = "-" if cfg["sign"] < 0 else " "

            return init_sign

        def permutations(cfg, strings):

            original, target, sign = strings
            
            perm_map = dict(zip(original.split(), target.split()))
            abs_p = [perm_map.get(p, p) for p in cfg["external_p"]]
            abs_h = [perm_map.get(h, h) for h in cfg["external_h"]]
            
            p_chars = "".join([cfg["char_p"][cfg["external_p"].index(p)] for p in abs_p]) if cfg["external_p"] else ""
            h_chars = "".join([cfg["char_h"][cfg["external_h"].index(h)] for h in abs_h]) if cfg["external_h"] else ""
            
            if p_chars:
                unique_p.add(p_chars)
                p_signs[p_chars] = "+" if ((-1.0 if sign == "-" else 1.0) * get_parity(abs_p, cfg["external_p"])) > 0 else "-"
            if h_chars:
                unique_h.add(h_chars)
                h_signs[h_chars] = "+" if ((-1.0 if sign == "-" else 1.0) * get_parity(abs_h, cfg["external_h"])) > 0 else "-"
            
            return "".join([cfg["label_mapping"][x] for x in (abs_p + abs_h)]).replace(cfg['star'], '')

        init_sign = initial_permutation(cfg)    
        einsum_calls.append(f"{init_sign} np.einsum('{cfg['outputs_subs']}->{cfg['outputs_subs']}', base_tensor)")

        for sign, _, original, target in cfg["matches"]:
            view_layout = permutations(cfg, [original, target, sign])
            
            einsum_calls.append(f"{sign} np.einsum('{view_layout}->{cfg['outputs_subs']}', base_tensor)")


        shorthand = " ".join([op for op in [classify(unique_p, cfg["char_p"]), classify(unique_h, cfg["char_h"])] if op])

        if self.verbose:
            print(f"# =====================================================================")
            print(f"# TCE ALGEBRAIC DECODER METADATA\n# Symmetries: [{shorthand}]\n# Target: {cfg['outputs_subs']}")
            print(f"# Particles: {sorted(list({f'{s}{l}' for l,s in p_signs.items()}))}\n# Holes:     {sorted(list({f'{s}{l}' for l,s in h_signs.items()}))}")
            print(f"# =====================================================================")
                  
        print(f"    base_tensor = {cfg['master_einsum']}\n    residual += (\n    " + "\n    ".join(einsum_calls) + "\n    )\n")

tce('Lccsd.txt')
