"""notebooks_R/src/*.R (percent 형식) → notebooks_R/*.ipynb 로 변환하고 (선택) 실행한다.
    # %% [markdown]   다음 줄부터 마크다운 셀 (각 줄 앞의 "# " 를 뗀다)
    # %%              다음 줄부터 코드 셀
실행: python3 build_notebooks.py [--execute] [--html] [이름필터 ...]   (.py 원본은 python3 커널)
경진대회 analysis_v2/build_notebooks.py 와 같은 방식.
"""
import os, subprocess, sys
from pathlib import Path
import nbformat as nbf

HERE = Path(__file__).resolve().parent
SRC, OUT = HERE / "src", HERE
ONLY = [a for a in sys.argv[1:] if not a.startswith("--")]


def convert(src):
    nb = nbf.v4.new_notebook()
    if src.suffix == ".py":
        nb.metadata = {"kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"}, "language_info": {"name": "python"}}
    else:
        nb.metadata = {"kernelspec": {"name": "ir", "display_name": "R", "language": "R"}, "language_info": {"name": "R"}}
    kind, lines = None, []

    def flush():
        if kind is None:
            return
        text = "\n".join(lines).strip("\n")
        if not text.strip():
            return
        if kind == "md":
            nb.cells.append(nbf.v4.new_markdown_cell("\n".join(l[2:] if l.startswith("# ") else l.lstrip("#") for l in text.split("\n"))))
        else:
            nb.cells.append(nbf.v4.new_code_cell(text))

    for line in src.read_text(encoding="utf-8").split("\n"):
        if line.startswith("# %%"):
            flush()
            kind, lines = ("md" if "[markdown]" in line else "code"), []
        else:
            lines.append(line)
    flush()
    dst = OUT / (src.stem + ".ipynb")
    nbf.write(nb, dst)
    return dst


for src in sorted(list(SRC.glob("*.R")) + list(SRC.glob("*.py"))):
    if ONLY and not any(o in src.name for o in ONLY):
        continue
    dst = convert(src)
    print("wrote", dst.name, flush=True)
    env = {**os.environ, "LANG": "en_US.UTF-8", "LC_ALL": "en_US.UTF-8"}
    if "--execute" in sys.argv:
        subprocess.run(["jupyter", "nbconvert", "--to", "notebook", "--execute", "--inplace",
                        "--ExecutePreprocessor.timeout=-1", "--allow-errors", str(dst)], check=False, cwd=OUT, env=env)
    if "--html" in sys.argv:
        (OUT / "html").mkdir(exist_ok=True)
        subprocess.run(["jupyter", "nbconvert", "--to", "html", "--output-dir", str(OUT / "html"), str(dst)], check=False, cwd=OUT, env=env)
