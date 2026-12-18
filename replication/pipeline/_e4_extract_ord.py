# -*- coding: UTF-8 -*-
# _e4_extract_ord.py — extract E3b 10-level ordinal alignment -> e4c_u2ord.tnt
import re, io, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))

seqs = []
with io.open("_exp/e3b.xml", encoding="utf-8") as f:
    for line in f:
        m = re.search(r'<sequence[^>]*taxon="([^"]+)"[^>]*value="([^"]+)"', line)
        if m:
            seqs.append((m.group(1), m.group(2).strip()))
assert len(seqs) == 214, len(seqs)
nchar = len(seqs[0][1])
assert all(len(s) == nchar for _, s in seqs)
states = set("".join(s for _, s in seqs))
with io.open("../e4_parsimony/e4c_u2ord.tnt", "w", encoding="ascii", newline="\n") as f:
    f.write("proc/;\n")
    f.write("cdata e4c_u2ord.tnt;\n")
    f.write("fcl %s;\n" % "".join(sorted(states)))
    f.write("%d %d\n" % (len(seqs), nchar))
    for name, s in seqs:
        f.write("%s %s\n" % (name, s))
    f.write("end;\n")
print("e4c_u2ord.tnt: %d taxa x %d chars, states=%s" % (len(seqs), nchar, "".join(sorted(states))))
