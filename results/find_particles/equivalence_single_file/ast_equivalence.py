import ast, sys
S="/private/tmp/claude-503/s/995909305819/scratchpad/"
C=S+"cand/"
def strip(n):
    for x in ast.walk(n):
        if isinstance(x,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef,ast.Module)) and ast.get_docstring(x):
            x.body=x.body[1:]
    return ast.dump(ast.parse(ast.unparse(n)))
def defs(path, inside=None):
    t=ast.parse(open(path,encoding="utf-8").read())
    body=t.body
    if inside:
        body=[n for n in t.body if isinstance(n,ast.FunctionDef) and n.name==inside][0].body
    return {n.name:n for n in body if isinstance(n,ast.FunctionDef)}, body
rc,_=defs(C+"raster_count.py")
mg,_=defs(S+"find_particles_merged.py", inside="_raster_count")
bad=[]
for k in rc:
    if k not in mg: bad.append("missing "+k)
    elif strip(rc[k])!=strip(mg[k]): bad.append("DIFFERS "+k)
print("raster_count functions compared:",len(rc),"problems:",bad)
fo,_=defs(C+"find_particles.py"); fn,_=defs(S+"find_particles_merged.py")
bad2=[]
for k in fo:
    if k=="_sibling":
        if k in fn: bad2.append("_sibling still present")
        continue
    if k not in fn: bad2.append("missing "+k)
    elif strip(fo[k])!=strip(fn[k]): bad2.append("DIFFERS "+k)
print("find_particles own functions compared:",len(fo)-1,"problems:",bad2)
import json
a=json.dumps(__import__("ast").literal_eval(ast.unparse([n for n in ast.parse(open(C+"find_particles.py",encoding="utf-8").read()).body if isinstance(n,ast.Assign) and n.targets[0].id=="SKILL"][0].value)),sort_keys=True)
b=json.dumps(__import__("ast").literal_eval(ast.unparse([n for n in ast.parse(open(S+"find_particles_merged.py",encoding="utf-8").read()).body if isinstance(n,ast.Assign) and getattr(n.targets[0],'id','')=="SKILL"][0].value)),sort_keys=True)
print("SKILL dict identical:",a==b)
