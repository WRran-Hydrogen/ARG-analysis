three = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L",
         "LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V","MSE":"M"}
for code, lab in [("1CI8", "EstB_Bgladioli"), ("4IVK", "EstU1"), ("3PTE", "R61_Streptomyces"), ("1KE4", "AmpC_Ecoli"), ("1BTL", "TEM1")]:
    s = []
    for l in open(f"data/structures/ref_pdbs/esterase_refs/{code}.pdb"):
        if l.startswith("SEQRES") and l[11] == "A":
            s += [three.get(x, "X") for x in l[19:].split()]
    print(f">{lab}_{code}\n{''.join(s)}")
