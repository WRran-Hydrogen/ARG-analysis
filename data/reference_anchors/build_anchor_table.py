import csv,re,collections
rows=[l.rstrip('\n').split('\t') for l in open('raw.tsv') if l.strip()]
extra=[ # unreviewed structural anchors found by targeted search
 ['PF00144','Q1I192','','Esterase (metagenomic, family VIII)','','uncultured bacterium pCosCE1','Bacteria|metagenome','', '388','1','7ATL','','unreviewed; PDB-backed esterase'],
 ['PF00144','K4DIE4','','Esterase a (EstA)','','Paenarthrobacter nitroguajacolicus','Bacteria|Bacillati|Actinomycetota','','372','1','3ZYT','','unreviewed; PDB-backed esterase'],
 ['PF00144','Q9ABH2','','Esterase A','','Caulobacter vibrioides CB15','Bacteria|Pseudomonadati|Pseudomonadota','','374','1','5GKV','','unreviewed; PDB-backed esterase'],
 ['PF00144','Q9V2D6','','Pab87 (Pbp-related beta-lactamase)','','Pyrococcus abyssi GE5','Archaea','', '447','1','2QMI','','unreviewed; archaeal Pab87 peptidase, PDB-backed'],
]
def grp(pf,n,ec):
    l=n.lower()
    if pf=='PF00144':
        if 'pab87' in l: return 'Archaeal Pab87-type peptidase'
        if re.search(r'beta-lactamase-like|lactb|domain-containing protein 2|gigasin',l) and 'esterase' not in l: return 'Eukaryotic LACTB / beta-lactamase-like'
        if re.search(r'^beta-lactamase|cephalosporinase|cmy',l): return 'Class C beta-lactamase (AmpC)'
        if re.search(r'carboxypeptidase|ampH|penicillin-binding|pbpx|dd-peptidase',l,re.I): return 'DD-peptidase / LMM-PBP (R61-like)'
        if 'd-aminopeptidase' in l: return 'D-aminopeptidase (DAP)'
        if re.search(r'esterase|teichoic|flp|fmta|methyl acetate|lipl|hydrolase m10|clz13|ungd',l): return 'Esterase / hydrolase (EstB-like, family VIII)'
        if '6-aminohexanoate' in l: return 'Nylon-oligomer hydrolase (NylB)'
        if re.search(r'acyltransferase|methylbutanoyltransferase|str5|str6|sdnr|mlch',l): return 'Fungal secondary-metabolite acyltransferase'
        if 'polyglycine' in l: return 'Fungal polyglycine hydrolase'
        return 'Other / uncharacterised'
    if pf=='PF00905':
        if re.search(r'oxa-|beta-lactamase',l): return 'Class D beta-lactamase (OXA)'
        if re.search(r'blar|mecr1|regulatory',l): return 'Beta-lactam sensor (BlaR1/MecR1)'
        if '2.4.99.28' in ec or re.search(r'transglycosylase|\b1[a-f]\b|pbp-?1|pona|\ba[123]\b|cell wall synthase',l): return 'Class A HMM-PBP (bifunctional)'
        return 'Class B HMM-PBP (monofunctional TPase)'
    if pf=='PF13354':
        if 'regulatory' in l: return 'Regulatory (BlaB-like)'
        return 'Class A beta-lactamase'
def subtype(pf,n):
    if pf!='PF13354': return ''
    for k in ['TEM','SHV','OXY','CTX-M','Toho','KPC','GES','SME','NMC','PER','VEB','CARB','PSE','ROB','BRO','L2','FAR','AST','AER','Ohio']:
        if k in n: return k
    return 'chromosomal/other'
check={'PBP 4','PBP-4B','PBP4b','PBP-2D','Penicillin-binding protein H','PBP 4*'}
out=[]
for r in rows+extra:
    pf,acc,eid,name,gene,org,lin,ec,ln,npdb,pdb,af,fn=r
    lin=re.sub(r' \((domain|kingdom|phylum|clade)\)','',lin)
    g=grp(pf,name,ec)
    note='unreviewed' if r in extra else ''
    if pf=='PF00905' and any(c in name for c in check): note='类别需人工核对'
    out.append(dict(pfam=pf,group=g,subtype=subtype(pf,name),accession=acc,entry_name=eid,protein=name,gene=gene,organism=org,lineage=lin,EC=ec,length=ln,n_PDB=int(npdb),PDB_examples=pdb,AlphaFold=('AF-%s-F1'%acc) if (af or acc) else '',function=fn,note=note))
# anchor recommendation
by=collections.defaultdict(list)
for o in out: by[(o['pfam'],o['group'])].append(o)
for k,L in by.items():
    L.sort(key=lambda o:-o['n_PDB'])
    chosen=[];seen=set()
    for o in L:
        key=(o['subtype'] or re.sub(r'[- ]?\d+$','',o['protein'].split(' (')[0]), o['lineage'].split('|')[-1])
        if o['n_PDB']>0 and key not in seen and len(chosen)<4:
            chosen.append(o);seen.add(key)
    if not chosen: chosen=[o for o in L if o['note']!='unreviewed'][:2]
    for o in L: o['recommend']='是' if o in chosen else ''
    for o in chosen:
        if o['n_PDB']==0: o['structure_source']='AlphaFold'
for o in out:
    o.setdefault('structure_source','PDB' if o['n_PDB']>0 else 'AlphaFold')
cols=['pfam','group','subtype','recommend','accession','entry_name','protein','gene','organism','lineage','EC','length','n_PDB','PDB_examples','structure_source','AlphaFold','function','note']
out.sort(key=lambda o:(o['pfam'],o['group'],o['recommend']!='是',-o['n_PDB']))
with open('anchor_candidates.tsv','w',newline='') as f:
    w=csv.DictWriter(f,cols,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(out)
c=collections.Counter((o['pfam'],o['group']) for o in out); r=collections.Counter((o['pfam'],o['group']) for o in out if o['recommend'])
for k in sorted(c): print(k[0],k[1],c[k],r[k],sep=' | ')
print(len(out),sum(r.values()))

# ---- manual curation of recommended anchors ----
REC={'P00811','P05364','P24735','Q48434','P15555','P0AD70','P32959','Q06317','Q9ZBA9','Q9KX40','O50608','Q7A3Q5','B6H6L7','Q1I192','K4DIE4','P07061','P83111','Q7KWX1','Q9Y7D1','C7YS44','Q9V2D6',
 'P02919','Q8DR59','P71707','O66874','P0AD68','P0AD65','P14677','G3XD46','P07944','P18357','P0A0B0','Q6XEC0','P14489','Q9L4P2','P13661',
 'P62593','P0AD64','A0A5R8T042','Q9F663','Q09HD0','P9WKD3','P00807','P00808','P37321','P16897'}
for o in out:
    o['recommend']='是' if o['accession'] in REC else ''
    o['structure_source']='PDB' if o['n_PDB']>0 else 'AlphaFold'
out.sort(key=lambda o:(o['pfam'],o['group'],o['recommend']!='是',-o['n_PDB']))
with open('anchor_candidates.tsv','w',newline='') as f:
    w=csv.DictWriter(f,cols,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(out)
print('REC found',sum(o['recommend']=='是' for o in out),'of',len(REC))
for o in out:
    if o['recommend']: print(o['pfam'],o['group'][:30],o['accession'],o['protein'][:45],o['n_PDB'],sep=' | ')
