"""Dependency-free, explicit structural rules (1-based residue indices)."""
from dataclasses import asdict, dataclass
import math


@dataclass(frozen=True)
class Rules:
    min_helices: int = 2
    max_helices: int = 4
    min_helix_pairs: int = 3
    max_tail_5: int = 8
    max_tail_3: int = 8
    allow_rna_wobble: bool = True
    contact_distance_angstrom: float = 5.0
    max_terminal_contact_fraction: float = 0.5

    def __post_init__(self):
        for name in ('min_helices','max_helices','min_helix_pairs','max_tail_5','max_tail_3'):
            value = getattr(self,name)
            if isinstance(value,bool) or not isinstance(value,int) or value < 0:
                raise ValueError(f'{name} must be a nonnegative integer')
        if not 1 <= self.min_helices <= self.max_helices or self.min_helix_pairs < 1:
            raise ValueError('Invalid helix limits')
        if not isinstance(self.allow_rna_wobble,bool):
            raise ValueError('allow_rna_wobble must be boolean')
        if not math.isfinite(self.contact_distance_angstrom) or self.contact_distance_angstrom <= 0:
            raise ValueError('Contact distance must be positive and finite')
        if not 0 < self.max_terminal_contact_fraction <= 1:
            raise ValueError('Contact fraction must be in(0,1]')

    def to_dict(self):
        return asdict(self)


def normalize(sequence, polymer_type, target=''):
    sequence = ''.join(str(sequence).split()).upper()
    kind = str(polymer_type).lower()
    if kind not in ('rna','dna'):
        raise ValueError('Specify polymer_type rna or dna (ACG-only sequences cannot identify chemistry)')
    if not sequence or not set(sequence) <= set('ACGU' if kind == 'rna' else 'ACGT'):
        raise ValueError(f'Expected unambiguous {kind.upper()} alphabet; no silent T/U conversion')
    if str(target).strip().upper() == 'OGA' and (kind != 'rna' or len(sequence) != 80):
        raise ValueError('OGA requires actual RNA sequence of exactly80 nt')
    return sequence


def validate_pairs(pairs, length):
    if len(pairs) != length:
        raise ValueError('Pair table length differs from sequence')
    for i,j in enumerate(pairs,1):
        if isinstance(j,bool) or not isinstance(j,int) or not 0 <= j <= length or j == i:
            raise ValueError(f'Invalid partner at position{i}: {j}')
        if j and pairs[j-1] != i:
            raise ValueError(f'Nonreciprocal pair{i},{j}; multiplets are not silently resolved')
    return list(pairs)


def parse_dotbracket(text, length=None):
    text = text.strip()
    opens='([{<'+'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
    closes=')]}>'+'abcdefghijklmnopqrstuvwxyz'
    stacks={c:[] for c in opens}; opposite=dict(zip(closes,opens))
    pairs=[0]*len(text)
    for i,c in enumerate(text,1):
        if c in stacks:stacks[c].append(i)
        elif c in opposite:
            stack=stacks[opposite[c]]
            if not stack:raise ValueError('Unbalanced dot-bracket')
            j=stack.pop();pairs[i-1]=j;pairs[j-1]=i
        elif c != '.':raise ValueError(f'Unsupported dot-bracket character{c!r}')
    if any(stacks.values()):raise ValueError('Unbalanced dot-bracket')
    return validate_pairs(pairs,len(text) if length is None else length)


def parse_bpseq(text, expected_sequence):
    rows=[]
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith('#'):continue
        parts=line.split()
        if not parts[0].isdigit():continue  # permitted format headers
        if len(parts)!=3:raise ValueError('Malformed BPSEQ row')
        rows.append((int(parts[0]),parts[1].upper(),int(parts[2])))
    if [r[0] for r in rows]!=list(range(1,len(expected_sequence)+1)):
        raise ValueError('BPSEQ indices missing/repeated/out of order')
    if ''.join(r[1] for r in rows)!=expected_sequence:raise ValueError('BPSEQ sequence mismatch')
    return validate_pairs([r[2] for r in rows],len(expected_sequence))


def parse_ct(text, expected_sequence):
    lines=[x for x in text.splitlines() if x.strip()]
    if not lines or int(lines[0].split()[0])!=len(expected_sequence):
        raise ValueError('CT length mismatch')
    if len(lines)!=len(expected_sequence)+1:raise ValueError('Expected exactly one complete CT structure')
    rows=[line.split() for line in lines[1:]]
    if any(len(r)<6 for r in rows):raise ValueError('Malformed CT row')
    if [int(r[0]) for r in rows]!=list(range(1,len(rows)+1)):
        raise ValueError('CT indices missing/repeated')
    if ''.join(r[1].upper() for r in rows)!=expected_sequence:raise ValueError('CT sequence mismatch')
    return validate_pairs([int(r[4]) for r in rows],len(expected_sequence))


def analyze_pairs(sequence, pairs, polymer_type='rna', rules=None):
    rules=rules or Rules()
    polymer_type = str(polymer_type).lower()
    sequence=normalize(sequence,polymer_type)
    pairs=validate_pairs(pairs,len(sequence))
    allowed={'AU','UA','GC','CG'} if polymer_type=='rna' else {'AT','TA','GC','CG'}
    if polymer_type=='rna' and rules.allow_rna_wobble:allowed|={'GU','UG'}
    complementary={(i,j) for i,j in enumerate(pairs,1) if j>i and sequence[i-1]+sequence[j-1] in allowed}
    excluded=[(i,j) for i,j in enumerate(pairs,1) if j>i and (i,j) not in complementary]
    helices=[]
    for i,j in sorted(complementary):
        if (i-1,j+1) in complementary:continue
        stack=[]
        while (i,j) in complementary:
            stack.append([i,j]);i+=1;j-=1
        if len(stack)>=rules.min_helix_pairs:helices.append(stack)
    # A non-complementary predicted pair does not hide a free terminal tail.
    paired={x for pair in complementary for x in pair}
    tail5=next((i-1 for i in range(1,len(sequence)+1) if i in paired),len(sequence))
    tail3=next((len(sequence)-i for i in range(len(sequence),0,-1) if i in paired),len(sequence))
    tails=sorted(set(range(1,tail5+1))|set(range(len(sequence)-tail3+1,len(sequence)+1)))
    failures=[]
    if not rules.min_helices<=len(helices)<=rules.max_helices:failures.append('helix_count')
    if tail5>rules.max_tail_5:failures.append('tail_5_length')
    if tail3>rules.max_tail_3:failures.append('tail_3_length')
    return {'sequence':sequence,'polymer_type':polymer_type,'pairs':pairs,'helices':helices,
            'helix_count':len(helices),'helix_pair_counts':[len(h) for h in helices],
            'tail_5_length':tail5,'tail_3_length':tail3,'terminal_positions':tails,
            'noncomplementary_pairs_ignored':excluded,'secondary_pass':not failures,
            'secondary_failures':failures,'rules':rules.to_dict()}


def evaluate_contacts(analysis, contacting_positions, rules=None):
    rules=rules or Rules(**analysis['rules'])
    n=len(analysis['sequence'])
    contacts=set(contacting_positions)
    if any(isinstance(i,bool) or not isinstance(i,int) or not 1<=i<=n for i in contacts):
        raise ValueError('Contact positions must be1-based RNA/DNA sequence indices')
    terminal=contacts & set(analysis['terminal_positions'])
    fraction=len(terminal)/len(contacts) if contacts else None
    passed=bool(contacts) and fraction < rules.max_terminal_contact_fraction
    return {'contacting_nt':len(contacts),'terminal_contacting_nt':len(terminal),
            'terminal_contact_fraction':fraction,'terminal_contact_positions':sorted(terminal),
            'contact_pass':passed,'contact_failure':None if passed else
            ('no_protein_contacts' if not contacts else 'terminal_interface_dominant'),
            'filter_pass':bool(analysis['secondary_pass'] and passed)}
