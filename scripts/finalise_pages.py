# Turn knitted chapter Markdown into site pages: add a title and menu position, and convert
# inline $...$ maths to $$...$$ (the form GitHub Pages' kramdown understands).
import re, glob, os
def inline_math(line):
    if line.strip().startswith("$$"): return line
    parts = re.split(r"(`[^`]*`)", line)
    for i in range(0, len(parts), 2):
        parts[i] = re.sub(r"(?<![\$\\])\$(?!\$)([^\$]+?)(?<!\\)\$(?!\$)", r"$$\1$$", parts[i])
    return "".join(parts)
for f in sorted(glob.glob(os.path.join(os.path.dirname(__file__), "..", "chapters", "Chapter_*.md"))):
    lines = open(f).read().split("\n")
    if lines[0] == "---":                       # already finalised
        continue
    num = int(re.match(r".*Chapter_(\d+)_", f).group(1))
    title = lines[0].strip()
    out, in_code = [], False
    for l in lines:
        if l.startswith("```"):
            in_code = not in_code; out.append(l); continue
        out.append(l if in_code else inline_math(l))
    front = ["---", f'title: "{title}"', f"nav_order: {num + 1}", "---", ""]
    open(f, "w").write("\n".join(front + out))
