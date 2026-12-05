import csv,re,collections
from Bio import SeqIO
v1=list(csv.DictReader(open('anchor_candidates.tsv'),delimiter='\t'))
byacc={r['accession']:r for r in v1}
# --- new UniProt rows
pf_of=lambda p: 'PF00905' if 'PF00905' in p else ('PF13354' if 'PF13354' in p else 'PF00144')
for r in csv.DictReader(open('new.tsv'),delimiter='\t'):
    a=r['Entry']
    if a in byacc: continue
    lin=re.sub(r' \((domain|kingdom|phylum|clade|realm)\)','',r[''])
    pdb=[x for x in r['PDB'].split(';') if x]
    row=dict(pfam=pf_of(r['Pfam']),group='',subtype='',recommend='',accession=a,entry_name=r['Entry Name'],protein=r['Protein names'],gene=r['Gene Names (primary)'],organism=r['Organism'],lineage=lin,EC=r['EC number'],length=r['Length'],n_PDB=str(len(pdb)),PDB_examples=','.join(pdb[:3]),structure_source='PDB' if pdb else 'AlphaFold',AlphaFold='AF-%s-F1'%a,function=r['Function [CC]'].replace('FUNCTION: ',''),note='unreviewed (added v2)')
    v1.append(row); byacc[a]=row
extra=[('AFU54388.1','PF00144','EstU1 carboxylesterase (family VIII)','uncultured bacterium (soil metagenome)','Bacteria|metagenome','426','4IVK','NCBI protein; not in UniProt'),
 ('WP_013445019.1','PF00905','Class B PBP (PBP_dimer+PASTA), sister of viral VC001 lineage','Paludibacter propionicigenes','Bacteria|Bacteroidota|Bacteroidia|Paludibacteraceae','711','','GTDB background; inside clade n2163'),
 ('WP_012573759.1','PF00905','Class B PBP (PBP_dimer+PASTA), sister of viral VC001 lineage','Azobacteroides pseudotrichonymphae','Bacteria|Bacteroidota|Bacteroidia|Azobacteroidaceae','715','','GTDB background; inside clade n2163'),
 ('WP_014203138.1','PF00905','Class B PBP (PBP_dimer+PASTA)','Owenweeksia hongkongensis','Bacteria|Bacteroidota|Bacteroidia|Schleiferiaceae','659','','GTDB background; nearest outside n2163'),
 ('WP_062038355.1','PF00905','Class B PBP (PBP_dimer+PASTA)','Lentimicrobium saccharophilum','Bacteria|Bacteroidota|Bacteroidia|Lentimicrobiaceae','699','','GTDB background; nearest outside n2163'),
 ('WP_233028209.1','PF00905','Class B PBP (PBP_dimer+PASTA)','Sinomicrobium kalidii','Bacteria|Bacteroidota|Bacteroidia|Flavobacteriaceae','666','','GTDB background; nearest outside n2163')]
for a,pf,name,org,lin,ln,pdb,note in extra:
    row=dict(pfam=pf,group='',subtype='',recommend='',accession=a,entry_name='',protein=name,gene='',organism=org,lineage=lin,EC='',length=ln,n_PDB='1' if pdb else '0',PDB_examples=pdb,structure_source='PDB' if pdb else 'AlphaFold/ESMFold',AlphaFold='',function='',note=note)
    v1.append(row); byacc[a]=row
# --- resolve flagged PBPs (from UniProt names: transglycosylase domain present => class A)
fix={'P40750':('Class A HMM-PBP (bifunctional)','核对完成：含转糖基酶结构域，class A'),
     'P70997':('Class A HMM-PBP (bifunctional)','核对完成：含转糖基酶结构域，class A'),
     'O32032':('Class B HMM-PBP (monofunctional TPase)','核对完成：无转糖基酶结构域，单功能转肽酶，class B'),
     'Q796K8':('Class B HMM-PBP (monofunctional TPase)','核对完成：无转糖基酶结构域，单功能转肽酶，class B')}
for a,(g,n) in fix.items(): byacc[a]['group']=g; byacc[a]['note']=n
# --- v2 recommended anchors: accession -> (anchor_group, BLDB/name check)
G={
'PF00144':{
 'Class C β-lactamase (AmpC)':{'P00811':'BLDB: EC-1','P05364':'BLDB: ACT (P99)','P24735':'PDC（BLDB 命名）','Q48434':'CMY-2'},
 'DD-peptidase / LMM-PBP (R61-like)':{'P15555':'R61','P0AD70':'AmpH','P32959':'PBP4*','Q0WHI2':'AmpH (Y. pestis)'},
 'D-aminopeptidase / D-stereospecific amidase':{'Q9ZBA9':'DAP','Q9LCC8':'DAA','P94288':'alkaline D-peptidase'},
 'Family VIII esterase (EstB-like)':{'Q9KX40':'EstB','AFU54388.1':'EstU1','Q1I192':'EstCE1','K4DIE4':'EstA (Arthrobacter)','P71778':'LipL'},
 'FmtA-like teichoic acid esterase':{'O50608':'FmtA','Q7A3Q5':'Flp'},
 'Fungal statin esterase / acyltransferase':{'B6H6L7':'PcEST','Q9Y7D1':'LovD','Q3S2U2':'MokF'},
 'Nylon-oligomer hydrolase (NylB)':{'P07061':'NylB','A0A6L8PZN3':'NylB-like (B. anthracis)'},
 'Eukaryotic LACTB / β-lactamase-like':{'P83111':'LACTB (human)','Q7KWX1':'BLML1 (Dictyostelium)','Q09621':'LACT-2 (C. elegans)'},
 'Fungal polyglycine hydrolase':{'C7YS44':'Fvan-CMP','A0A0A7LRQ7':'EsCMP'},
 'Archaeal Pab87-type peptidase':{'Q9V2D6':'Pab87','A0A160VS87':'Pab87-like (Thermococcus)','A2BLL8':'Pab87-like (Hyperthermus)'},
 'Phage-encoded PF00144 (contrast)':{'Q9B091':'Bxb1 minor tail protein','A0A088FA76':'mycobacteriophage DD-carboxypeptidase'},
 'Structure-backed, function unassigned':{'B6VTD5':'Phocaeicola dorei','Q9HT32':'P. aeruginosa PA5542'}},
'PF00905':{
 'Class A HMM-PBP (bifunctional)':{'P02919':'PBP1B','Q8DR59':'PBP1A','O66874':'PBP1A','P71707':'PonA1'},
 'Class B HMM-PBP (monofunctional TPase)':{'P0AD68':'FtsI','P0AD65':'MrdA','P14677':'PBP2x','G3XD46':'PBP3','P07944':'PBP2a (mecA)'},
 'Bacteroidota class B PBP (pseudo-PBP donor side)':{'WP_013445019.1':'','WP_012573759.1':'','WP_014203138.1':'','WP_062038355.1':'','WP_233028209.1':''},
 'β-lactam sensor (BlaR1/MecR1)':{'P18357':'BlaR1','P0A0B0':'MecR1'},
 'Class D β-lactamase (OXA)':{'Q6XEC0':'OXA-48','P14489':'OXA-10','Q9L4P2':'BLDB: OXA-23','P13661':'OXA-1','A0A5C6M0R4':'blaOXA (Chitinophaga, Bacteroidota)'}},
'PF13354':{
 'Class A1, Gram-negative':{'P62593':'BLDB: TEM','P0AD64':'SHV-1','A0A5R8T042':'CTX-M-15','Q9F663':'KPC-2','Q09HD0':'GES-5'},
 'Class A1, Gram-positive / Actinomycetota':{'P9WKD3':'BlaC','P00807':'PC1 (BlaZ)','P00808':'BLDB: BlaP-1'},
 'Class A2 (PER/VEB/CfxA-type)':{'P37321':'PER-1','O87489':'VEB-1','P30899':'CfxA (BLDB 家族)','E2NI36':'CepA-like (B. cellulosilyticus)'},
 'Phage-encoded PF13354 (contrast)':{'A0A1B0VBP7':'CTX-M-like, Salmonella phage SJ46','A0A7G8LIK0':'Gordonia phage tape measure protein (domain only)'}}}
for r in v1: r['recommend']=''; r['anchor_group']=''; r['name_check']=''
n=0
for pf,gs in G.items():
    for g,d in gs.items():
        assert 2<=len(d)<=5,(g,len(d))
        for a,nm in d.items():
            r=byacc[a]; r['recommend']='是'; r['anchor_group']=g; r['name_check']=nm; n+=1
            if not r['group']: r['group']=g
for r in v1:
    if not r['group']: r['group']='(added v2)'
print('anchors',n)
cols=['pfam','group','anchor_group','recommend','name_check','accession','entry_name','protein','gene','organism','lineage','EC','length','n_PDB','PDB_examples','structure_source','AlphaFold','function','note']
gorder={g:i for pf in G for i,g in enumerate(G[pf])}
v1.sort(key=lambda r:(r['pfam'],r['recommend']!='是',gorder.get(r['anchor_group'],99),r['group'],-int(r['n_PDB'] or 0)))
with open('anchor_candidates_v2.tsv','w',newline='') as f:
    w=csv.DictWriter(f,cols,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(v1)
# fasta
seqs={}
for fn in ['anchors.faa','new.faa','estu1.faa']:
    for s in SeqIO.parse(fn,'fasta'):
        a=s.id.split('|')[1]; seqs[a]=s
for s in SeqIO.parse('bacteroidota_classB.faa','fasta'):
    seqs[s.id.split('|')[-1]]=s
out=[]
for pf,gs in G.items():
    for g,d in gs.items():
        for a in d:
            s=seqs[a]; s.id=f"{pf}|{re.sub(r'[^A-Za-z0-9]+','_',g).strip('_')}|{a}"; s.description=byacc[a]['protein'][:60]+' | '+byacc[a]['organism'][:40]
            out.append(s)
SeqIO.write(out,'recommended_anchors_v2.faa','fasta')
print('fasta',len(out))
for pf,gs in G.items():
    print(pf,sum(len(d) for d in gs.values()),'; '.join(f'{g} {len(d)}' for g,d in gs.items()))
print('noPDB',[a for pf in G for g in G[pf] for a in G[pf][g] if byacc[a]['n_PDB'] in ('0','')])
