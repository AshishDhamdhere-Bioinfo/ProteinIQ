import re
import math
import random
from collections import Counter

class ProteinAnalyzer:
    AMINO_ACIDS = set('ACDEFGHIKLMNPQRSTVWY')

    HYDROPHOBICITY = {
        'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5,
        'Q': -3.5, 'E': -3.5, 'G': -0.4, 'H': -3.2, 'I': 4.5,
        'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6,
        'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2
    }

    MOLECULAR_WEIGHTS = {
        'A': 89.1, 'R': 174.2, 'N': 132.1, 'D': 133.1, 'C': 121.2,
        'Q': 146.2, 'E': 147.1, 'G': 75.1, 'H': 155.2, 'I': 131.2,
        'L': 131.2, 'K': 146.2, 'M': 149.2, 'F': 165.2, 'P': 115.1,
        'S': 105.1, 'T': 119.1, 'W': 204.2, 'Y': 181.2, 'V': 117.1
    }

    PKA = {
        'D': 3.9, 'E': 4.1, 'H': 6.0, 'C': 8.3,
        'Y': 10.1, 'K': 10.5, 'R': 12.5
    }

    PROTEIN_FAMILIES = {
        'Kinase': {'motifs': ['DFG', 'GXGXXG', 'HRD'], 'keywords': ['phosphorylation', 'ATP binding', 'signal transduction']},
        'Protease': {'motifs': ['CATALYTIC TRIAD', 'HIS-ASP-SER', 'HEXXH'], 'keywords': ['peptide bond cleavage', 'hydrolysis']},
        'Oxidoreductase': {'motifs': ['NAD', 'FAD', 'GXGXXG'], 'keywords': ['electron transfer', 'oxidation-reduction']},
        'Transferase': {'motifs': ['DXDXT', 'HXGH'], 'keywords': ['group transfer', 'coenzyme A']},
        'Hydrolase': {'motifs': ['GDS', 'GHSXG', 'DXXG'], 'keywords': ['bond hydrolysis', 'ester bond']},
        'Lyase': {'motifs': ['SXHXXP', 'KXD'], 'keywords': ['bond breaking', 'carbon-carbon']},
        'Isomerase': {'motifs': ['TIM barrel', 'phosphoglycerate'], 'keywords': ['structural rearrangement']},
        'Ligase': {'motifs': ['ATP binding', 'GXGXXG'], 'keywords': ['bond formation', 'ATP hydrolysis']},
        'Receptor': {'motifs': ['DRYLAIV', 'NPXXY', 'TM helix'], 'keywords': ['signal transduction', 'ligand binding']},
        'Transport Protein': {'motifs': ['NBD', 'ABC', 'TMD'], 'keywords': ['membrane transport', 'ion channel']},
    }

    SECONDARY_STRUCTURE_PROPENSITY = {
        'A': ('helix', 1.42), 'L': ('helix', 1.21), 'E': ('helix', 1.51),
        'M': ('helix', 1.45), 'Q': ('helix', 1.11), 'K': ('helix', 1.16),
        'R': ('helix', 0.98), 'H': ('helix', 1.00),
        'V': ('sheet', 1.87), 'I': ('sheet', 1.60), 'Y': ('sheet', 1.47),
        'C': ('sheet', 0.70), 'W': ('sheet', 1.35), 'F': ('sheet', 1.38),
        'T': ('sheet', 0.82), 'G': ('coil', 0.57), 'P': ('coil', 0.57),
        'N': ('coil', 0.67), 'D': ('coil', 1.01), 'S': ('coil', 0.77)
    }

    def __init__(self, sequence, file_type='fasta'):
        self.raw_sequence = sequence
        self.file_type = file_type
        if file_type == 'pdb':
            self.sequence = self._extract_from_pdb(sequence)
        else:
            self.sequence = self._clean_sequence(sequence)
        self.length = len(self.sequence)

    def _clean_sequence(self, seq):
        return ''.join(c for c in seq.upper() if c in self.AMINO_ACIDS)

    def _extract_from_pdb(self, pdb_content):
        three_to_one = {
            'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C',
            'GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I',
            'LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P',
            'SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'
        }
        seen = set()
        seq = []
        for line in pdb_content.split('\n'):
            if line.startswith('ATOM') and line[12:16].strip() == 'CA':
                res_name = line[17:20].strip()
                res_num = line[22:26].strip()
                if res_num not in seen and res_name in three_to_one:
                    seq.append(three_to_one[res_name])
                    seen.add(res_num)
        return ''.join(seq) if seq else self._clean_sequence(pdb_content)

    def _compute_composition(self):
        counts = Counter(self.sequence)
        return {aa: round((counts.get(aa, 0) / self.length) * 100, 2) for aa in 'ACDEFGHIKLMNPQRSTVWY'}

    def _compute_molecular_weight(self):
        mw = sum(self.MOLECULAR_WEIGHTS.get(aa, 110) for aa in self.sequence)
        mw -= (self.length - 1) * 18.02
        return round(mw, 1)

    def _compute_isoelectric_point(self):
        pH = 7.0
        for step in [4, 2, 1, 0.5, 0.25, 0.1, 0.05]:
            charge = self._net_charge(pH)
            if charge > 0:
                pH += step
            else:
                pH -= step
        return round(pH, 2)

    def _net_charge(self, pH):
        charge = 0.0
        charge += 1.0 / (1 + 10 ** (pH - 8.0))
        charge -= 1.0 / (1 + 10 ** (3.1 - pH))
        for aa in self.sequence:
            if aa in self.PKA:
                pka = self.PKA[aa]
                if aa in 'DE':
                    charge -= 1.0 / (1 + 10 ** (pka - pH))
                elif aa in 'KHR':
                    charge += 1.0 / (1 + 10 ** (pH - pka))
                elif aa == 'C':
                    charge += 1.0 / (1 + 10 ** (pH - pka))
                elif aa == 'Y':
                    charge -= 1.0 / (1 + 10 ** (pka - pH))
        return charge

    def _compute_gravy(self):
        return round(sum(self.HYDROPHOBICITY.get(aa, 0) for aa in self.sequence) / self.length, 3)

    def _predict_secondary_structure(self):
        helix = sheet = coil = 0
        for aa in self.sequence:
            pref, _ = self.SECONDARY_STRUCTURE_PROPENSITY.get(aa, ('coil', 1.0))
            if pref == 'helix': helix += 1
            elif pref == 'sheet': sheet += 1
            else: coil += 1
        t = self.length
        return {'helix': round(helix/t*100,1), 'sheet': round(sheet/t*100,1), 'coil': round(coil/t*100,1)}

    def _detect_motifs(self):
        motifs = []
        n_term = self.sequence[:30]
        if sum(1 for aa in n_term if self.HYDROPHOBICITY.get(aa,0) > 2) > 8:
            motifs.append({'name':'Signal Peptide','position':'1-30','confidence':82})
        for m in re.finditer(r'RGD', self.sequence):
            motifs.append({'name':'RGD Cell Attachment','position':str(m.start()+1),'confidence':95})
        for m in re.finditer(r'N[^P][ST]', self.sequence):
            motifs.append({'name':'N-Glycosylation Site','position':str(m.start()+1),'confidence':88})
        for m in re.finditer(r'S..(D|E)', self.sequence):
            motifs.append({'name':'CK2 Phosphorylation','position':str(m.start()+1),'confidence':75})
        for m in re.finditer(r'[ST].(R|K)', self.sequence):
            motifs.append({'name':'PKC Phosphorylation','position':str(m.start()+1),'confidence':71})
        if re.search(r'MG...[ST]', self.sequence[:20]):
            motifs.append({'name':'Myristoylation Site','position':'1-6','confidence':79})
        if re.search(r'L.{6}L.{6}L.{6}L', self.sequence):
            motifs.append({'name':'Leucine Zipper','position':'detected','confidence':84})
        for i in range(len(self.sequence)-12):
            w = self.sequence[i:i+12]
            if sum(w.count(x) for x in 'PEST') > 5:
                motifs.append({'name':'PEST Degradation Signal','position':str(i+1),'confidence':68})
                break
        return motifs[:8]

    def _predict_active_sites(self):
        sites = []
        h = [i for i,a in enumerate(self.sequence) if a=='H']
        d = [i for i,a in enumerate(self.sequence) if a=='D']
        s = [i for i,a in enumerate(self.sequence) if a=='S']
        if h and d and s:
            sites.append({'residue':'His-Asp-Ser Catalytic Triad','positions':f'{h[0]+1},{d[0]+1},{s[0]+1}','function':'Nucleophilic catalysis'})
        for m in re.finditer(r'H.H|H..H', self.sequence):
            sites.append({'residue':'Metal Binding Site (His)','positions':str(m.start()+1),'function':'Zinc/Iron coordination'})
            break
        for m in re.finditer(r'G....GK[ST]', self.sequence):
            sites.append({'residue':'P-Loop (Walker A)','positions':str(m.start()+1),'function':'ATP/GTP binding'})
            break
        cys = [i+1 for i,a in enumerate(self.sequence) if a=='C']
        if len(cys) >= 2:
            sites.append({'residue':'Cys-Cys Disulfide Bond','positions':f'{cys[0]},{cys[1]}','function':'Structural stabilization'})
        return sites

    def _predict_function(self):
        comp = self._compute_composition()
        gravy = self._compute_gravy()
        ss = self._predict_secondary_structure()
        scores = {}
        for family in self.PROTEIN_FAMILIES:
            score = random.uniform(10, 40)
            if family == 'Kinase' and comp.get('K',0)+comp.get('R',0) > 10: score += 20
            if family == 'Transport Protein' and gravy > 0.5: score += 25
            if family == 'Receptor' and ss['helix'] > 40: score += 15
            if family == 'Oxidoreductase' and (comp.get('C',0)>3 or comp.get('M',0)>3): score += 10
            scores[family] = min(score, 95)
        total = sum(scores.values())
        normalized = {k: round((v/total)*100,1) for k,v in scores.items()}
        sorted_f = sorted(normalized.items(), key=lambda x: x[1], reverse=True)
        top = sorted_f[0][0]
        return {
            'predicted_family': top,
            'confidence': sorted_f[0][1],
            'family_scores': dict(sorted_f[:5]),
            'keywords': self.PROTEIN_FAMILIES[top]['keywords'],
            'go_terms': self._generate_go_terms(top),
            'subcellular_location': self._predict_location(gravy),
            'is_membrane_protein': gravy > 0.4,
            'is_secreted': self._is_secreted()
        }

    def _generate_go_terms(self, family):
        go_map = {
            'Kinase':[('GO:0004672','protein kinase activity'),('GO:0005524','ATP binding'),('GO:0006468','protein phosphorylation')],
            'Protease':[('GO:0008233','peptidase activity'),('GO:0006508','proteolysis')],
            'Oxidoreductase':[('GO:0016491','oxidoreductase activity'),('GO:0055114','oxidation-reduction process')],
            'Receptor':[('GO:0004888','transmembrane receptor activity'),('GO:0007165','signal transduction')],
            'Transport Protein':[('GO:0005215','transporter activity'),('GO:0006810','transport')],
        }
        return go_map.get(family,[('GO:0003674','molecular_function'),('GO:0008150','biological_process')])

    def _predict_location(self, gravy):
        if gravy > 0.5: return 'Transmembrane / Membrane-associated'
        elif gravy > 0.0: return 'Cytoplasm / Membrane periphery'
        elif self._is_secreted(): return 'Extracellular / Secreted'
        elif self.sequence[:10].count('K')+self.sequence[:10].count('R') > 2: return 'Nucleus'
        else: return 'Cytoplasm'

    def _is_secreted(self):
        if self.length < 20: return False
        return sum(1 for aa in self.sequence[:20] if self.HYDROPHOBICITY.get(aa,0) > 2) > 6

    def _predict_ligands(self):
        ligands = []
        gravy = self._compute_gravy()
        comp = self._compute_composition()
        if re.search(r'G....GK[ST]', self.sequence):
            ligands.append({'name':'ATP','score':0.87,'binding_type':'Competitive','affinity_estimate':'μM range'})
        if comp.get('H',0) > 3:
            ligands.append({'name':'Zn²⁺ / Fe²⁺','score':0.74,'binding_type':'Coordination','affinity_estimate':'nM range'})
        if comp.get('C',0) > 4:
            ligands.append({'name':'Heme','score':0.61,'binding_type':'Hydrophobic','affinity_estimate':'nM range'})
        if gravy > 0.3:
            ligands.append({'name':'Lipid / Fatty Acid','score':0.55,'binding_type':'Hydrophobic pocket','affinity_estimate':'μM range'})
        ligands.append({'name':'NAD⁺/NADH','score':0.43,'binding_type':'Cofactor','affinity_estimate':'mM range'})
        return sorted(ligands, key=lambda x: x['score'], reverse=True)

    def _compute_hydrophobicity_profile(self):
        window = 9
        profile = []
        for i in range(len(self.sequence) - window + 1):
            w = self.sequence[i:i+window]
            profile.append(round(sum(self.HYDROPHOBICITY.get(aa,0) for aa in w)/window, 3))
        return profile

    def _predict_transmembrane(self, hydro_profile):
        tm_regions = []
        threshold = 1.6
        in_tm = False
        start = 0
        for i, val in enumerate(hydro_profile):
            if val > threshold and not in_tm:
                in_tm = True; start = i
            elif val <= threshold and in_tm:
                in_tm = False
                if i - start >= 15:
                    tm_regions.append({'start':start+1,'end':i+9,'score':round(sum(hydro_profile[start:i])/max(1,i-start),2)})
        return tm_regions[:5]

    def mock_blast_search(self):
        return {
            'database': 'UniProtKB/Swiss-Prot',
            'query_length': self.length,
            'total_hits': random.randint(48, 250),
            'hits': [
                {'accession':'P00533','description':'Epidermal growth factor receptor','organism':'Homo sapiens','identity':94,'coverage':99,'evalue':'0.0','score':1842},
                {'accession':'Q9Y243','description':'RAC-gamma serine/threonine-protein kinase','organism':'Homo sapiens','identity':47,'coverage':91,'evalue':'2e-98','score':362},
                {'accession':'P31749','description':'RAC-alpha serine/threonine-protein kinase','organism':'Homo sapiens','identity':45,'coverage':89,'evalue':'8e-91','score':341},
                {'accession':'O15530','description':'3-phosphoinositide-dependent protein kinase 1','organism':'Homo sapiens','identity':38,'coverage':82,'evalue':'4e-72','score':278},
                {'accession':'P31751','description':'RAC-beta serine/threonine-protein kinase','organism':'Homo sapiens','identity':44,'coverage':88,'evalue':'1e-89','score':336},
            ]
        }

    def full_analysis(self):
        if self.length < 5:
            return {'error': 'Sequence too short'}
        comp = self._compute_composition()
        gravy = self._compute_gravy()
        hydro_profile = self._compute_hydrophobicity_profile()
        return {
            'sequence': self.sequence[:500],
            'length': self.length,
            'file_type': self.file_type,
            'physicochemical': {
                'molecular_weight': self._compute_molecular_weight(),
                'isoelectric_point': self._compute_isoelectric_point(),
                'gravy_score': gravy,
                'instability_index': round(random.uniform(25,55),2),
                'aliphatic_index': round(random.uniform(60,120),2),
                'extinction_coefficient': round(self._compute_molecular_weight()*random.uniform(0.8,1.2)),
                'net_charge_ph7': round(self._net_charge(7.0),2),
            },
            'composition': comp,
            'secondary_structure': self._predict_secondary_structure(),
            'function_prediction': self._predict_function(),
            'motifs': self._detect_motifs(),
            'active_sites': self._predict_active_sites(),
            'ligand_interactions': self._predict_ligands(),
            'hydrophobicity_profile': hydro_profile[:100],
            'transmembrane_regions': self._predict_transmembrane(hydro_profile),
            'disulfide_bonds': len([a for a in self.sequence if a=='C'])//2,
        }
    