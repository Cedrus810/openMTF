import re, sys, os
R='/home/kasuga/scratch/openMTF_p0/refdata/runs/p3r_m1'
pat=re.compile(r'^(\s+\d+\s+\S+\s+\d+\(..\)\s+\d+\s|\s*Shell\s+\d+ Type:|\s+\d+\s+[SPDFGH]\s+\d+\(|\s*Atom\s+\d+\(..\)|\s*Sum\s+s:|\s*Total net charge|\s*Fragment|\s+\d+\(..\)\s|\s+Total\s+s|\s+[pdfgh]\s+-?\d)')
NUM=re.compile(r'[-+]?\d+\.\d+|\*{3,}')
def sel(text): return [l.rstrip() for l in text.splitlines() if pat.match(l)]
tot=fail=lines_bad=text_diff=0; bad_files=[]
for stem in open('stems2.txt').read().split():
    ref=open(f'{R}/{stem}/nt1/stdout.txt',errors='replace').read()
    segs=ref.split('If outputting atom coordinates with charges')[:5]
    for k,m in enumerate([5,6,7,8,9]):
        seg=segs[k]
        if k>0: seg=seg.split('Charge Equilibration (QEq) and EQEq atomic charges',)[-1]
        rl=sel(seg); cl=sel(open(f'{stem}/cpp_{m}.txt').read())
        if len(rl)!=len(cl): lines_bad+=1; bad_files.append((stem,m,'lines',len(rl),len(cl))); continue
        for a,b in zip(rl,cl):
            if a.replace('-0.00000',' 0.00000')!=b.replace('-0.00000',' 0.00000'): text_diff+=1
            na=NUM.findall(a); nb=NUM.findall(b)
            if len(na)!=len(nb): fail+=1; bad_files.append((stem,m,a,b)); continue
            for x,y in zip(na,nb):
                tot+=1
                if '*' in x or '*' in y:
                    if x!=y: fail+=1; bad_files.append((stem,m,a,b))
                    continue
                u=10**-len(x.split('.')[1])
                if abs(float(x)-float(y))>u*(1+1e-9): fail+=1; bad_files.append((stem,m,a,b))
print('values',tot,'failed',fail,'line-count mismatches',lines_bad,'text-different lines',text_diff)
for b in bad_files[:12]: print(b)
