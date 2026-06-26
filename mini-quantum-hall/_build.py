#!/usr/bin/env python3
import os, sys

base = r"F:
ano-everything\mini-pure-physics. mini-condensed-matter\mini-quantum-hall"

def w(relpath, content):
    fullpath = os.path.join(base, relpath)
    os.makedirs(os.path.dirname(fullpath), exist_ok=True)
    with open(fullpath, "w", encoding="utf-8") as f:
        f.write(content)
    n = content.count(chr(10)) + 1
    return n

total = 0
print("Building...")
