"""Pull the data table out of a JMP project/script (.jrp) into a CSV.

Usage: python tools/jrp_to_csv.py input.jrp output.csv [script_skeleton.txt]
Only reads 'New Column(... Set Values(...))' blocks; runs nothing from the file.
"""
import re, sys, json
import pandas as pd, numpy as np
s=open(sys.argv[1],encoding='utf-8-sig').read()
cols={}
for m in re.finditer(r'New Column\(\s*"([^"]*)"', s):
    name=m.group(1)
    i=s.find('Set Values(', m.end())
    j=i+len('Set Values(')
    op=s[j]; cl={'{':'}','[':']'}[op]
    k=s.find(cl, j)
    body=s[j+1:k]
    if op=='{':
        vals=re.findall(r'"((?:[^"\\]|\\.)*)"', body)
    else:
        vals=[np.nan if v.strip()=='.' else float(v) for v in body.replace('\n',' ').replace('\t',' ').split(',')]
    cols[name]=vals
    print(name, len(vals), file=sys.stderr)
df=pd.DataFrame(cols)
df.to_csv(sys.argv[2], index=False)
# skeleton
t=re.sub(r'Set Values\(\{[^}]*\}\)','Set Values({...})',s)
t=re.sub(r'Set Values\(\[[^\]]*\]\)','Set Values([...])',t)
t=re.sub(r'Rows\(\[[^\]]*\]\)','Rows([...])',t)
if len(sys.argv) > 3:
    open(sys.argv[3],'w').write(t)
