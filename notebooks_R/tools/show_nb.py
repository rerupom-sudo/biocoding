import nbformat, re, sys
nb = nbformat.read(sys.argv[1], 4)
maxc = int(sys.argv[2]) if len(sys.argv) > 2 else 900
for i, c in enumerate(nb.cells):
    if c.cell_type != "code": continue
    for o in c.outputs:
        if o.output_type == "error": print(f"[{i}] ERROR", o.ename, re.sub(r"\x1b\[[0-9;]*m", "", o.evalue)[:500])
        elif o.output_type == "stream" and "built under" not in o.text: print(f"[{i}]", o.text[:maxc])
        elif "text/html" in o.get("data", {}): print(f"[{i}] TABLE", re.sub(r"\s+", " ", re.sub("<[^>]+>", " ", o["data"]["text/html"]))[:maxc])
        elif "text/plain" in o.get("data", {}): print(f"[{i}]", o["data"]["text/plain"][:maxc])
