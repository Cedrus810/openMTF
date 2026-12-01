"""Extract structure from Multiwfn Fortran sources: modules, uses, routines, calls."""
import re, sys, json, pathlib
src = pathlib.Path(sys.argv[1]); out = pathlib.Path(sys.argv[2])
files = sorted([p for p in src.glob('*.f90')] + [p for p in src.glob('*.F')] +
               [p for p in (src/'libreta_hybrid').glob('*.f90')] + [p for p in (src/'ext').glob('*.f90')])
re_mod = re.compile(r'^\s*module\s+(\w+)\s*$', re.I)
re_use = re.compile(r'^\s*use\s+(\w+)', re.I)
re_rt  = re.compile(r'^\s*(?:(?:recursive|pure|elemental|impure)\s+)*(?:(?:real\*8|integer|real|logical|character\*?\d*|complex\*16|double precision|type\(\w+\))\s+)?(subroutine|function)\s+(\w+)', re.I)
re_end = re.compile(r'^\s*end\s+(subroutine|function)', re.I)
re_call= re.compile(r'\bcall\s+(\w+)', re.I)
data = {}
for p in files:
    rel = str(p.relative_to(src))
    d = {'lines':0,'modules':[],'uses':set(),'routines':[]}
    cur=None
    for i,l in enumerate(p.read_text(errors='replace').splitlines(),1):
        d['lines']+=1
        s=l.split('!')[0]
        if p.suffix=='.F' and l[:1] in 'cC*': continue
        m=re_mod.match(s)
        if m and m.group(1).lower()!='procedure': d['modules'].append(m.group(1).lower())
        m=re_use.match(s)
        if m: d['uses'].add(m.group(1).lower())
        if re_end.match(s):
            if cur: cur['end']=i; cur=None
            continue
        m=re_rt.match(s)
        if m:
            cur={'kind':m.group(1).lower(),'name':m.group(2).lower(),'start':i,'calls':set()}
            d['routines'].append(cur); continue
        if cur:
            for c in re_call.findall(s): cur['calls'].add(c.lower())
    d['uses']=sorted(d['uses'])
    for r in d['routines']: r['calls']=sorted(r['calls']); r['len']=r.get('end',r['start'])-r['start']+1
    data[rel]=d
out.write_text(json.dumps(data,indent=1))
print(len(data),'files;',sum(len(d['routines']) for d in data.values()),'routines;',
      sum(len(d['modules']) for d in data.values()),'modules')
