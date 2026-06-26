import os, sys
base = r"F:
ano-everything\mini-pure-physics. mini-condensed-matter\mini-quantum-hall"
def write_file(relpath, content):
    fullpath = os.path.join(base, relpath)
    os.makedirs(os.path.dirname(fullpath), exist_ok=True)
    with open(fullpath, "w", encoding="utf-8") as f:
        f.write(content)
    lines = content.count(chr(10)) + (1 if content and not content.endswith(chr(10)) else 0)
    return fullpath, lines
# Test
p, n = write_file("include/_test.txt", "hello world
")
print(f"OK: {p} ({n} lines)")
os.remove(p)
