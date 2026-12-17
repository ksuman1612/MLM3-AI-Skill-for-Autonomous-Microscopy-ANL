"""Static rules for a skill file. The official bench does not enforce them, so the factory does, before anything runs."""
import ast
import sys

ALLOWED = ("numpy", "scipy", "skimage", "math", "time", "autoscript_tem_microscope_client.enumerations",
           "autoscript_tem_microscope_client.structures")
BANNED_NAMES = {"eval", "exec", "compile", "open", "input", "globals", "locals", "vars", "getattr", "setattr", "delattr", "breakpoint"}
BANNED_ATTRS = {"service", "configuration", "get_value", "set_value", "ctypeslib", "f2py", "load", "save", "savez", "savetxt",
                "loadtxt", "fromfile", "tofile", "memmap", "genfromtxt", "DataSource", "imread", "imsave", "io", "datasets"}


def check(source: str) -> list[str]:
    """Violations as readable strings (empty: the file may run)."""
    try:
        tree = ast.parse(source)
    except SyntaxError as e:
        return ["syntax error, line %s: %s" % (e.lineno, e.msg)]
    bad = []
    for n in ast.walk(tree):
        line = getattr(n, "lineno", 0)
        mods = [a.name for a in n.names] if isinstance(n, ast.Import) else [n.module or ""] if isinstance(n, ast.ImportFrom) else []
        if isinstance(n, ast.ImportFrom):
            bad += ["line %d: import of %s is not allowed" % (line, a.name) for a in n.names if a.name in BANNED_ATTRS]
        bad += ["line %d: import of %s is not allowed" % (line, m) for m in mods
                if not any(m == a or m.startswith(a + ".") for a in ALLOWED)]
        if isinstance(n, ast.Name) and (n.id in BANNED_NAMES or n.id.startswith("__")):
            bad.append("line %d: %s is not allowed" % (line, n.id))
        if isinstance(n, ast.Attribute) and (n.attr in BANNED_ATTRS or n.attr.startswith("__")):
            bad.append("line %d: attribute .%s is not allowed" % (line, n.attr))
        if isinstance(n, ast.Constant) and isinstance(n.value, str) and n.value.startswith("twin."):
            bad.append("line %d: twin.* calls are not allowed in a skill" % line)
    top = {t.id for n in tree.body if isinstance(n, ast.Assign) for t in n.targets if isinstance(t, ast.Name)}
    if "SKILL" not in top:
        bad.append("no SKILL dictionary at module level")
    if not any(isinstance(n, ast.FunctionDef) and n.name == "run" for n in tree.body):
        bad.append("no run(microscope, **params) function")
    return bad


if __name__ == "__main__":
    problems = {f: check(open(f, encoding="utf-8").read()) for f in sys.argv[1:]}
    for f, p in problems.items():
        print(f, "ok" if not p else p)
    sys.exit(any(problems.values()))
