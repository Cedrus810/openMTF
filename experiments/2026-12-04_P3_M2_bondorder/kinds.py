import sys, os
sys.path.insert(0,'/home/kasuga/scratch/openMTF_build/python'); import openmtf
E='/home/ruigengji/openMTF/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples'
for f in sorted(os.listdir(E)):
    if not f.endswith(('.fch','.fchk','.wfn','.molden','.mwfn','.wfx')): continue
    try:
        w=openmtf.load(os.path.join(E,f))
    except Exception as e:
        continue
    zs=[a for a in w.atoms] if hasattr(w,'atoms') else []
    print(f, w.kind if hasattr(w,'kind') else '?', w.natoms, w.nmo if hasattr(w,'nmo') else '')
