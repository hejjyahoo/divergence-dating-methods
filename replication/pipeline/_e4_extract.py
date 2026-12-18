# -*- coding: UTF-8 -*-
# _e4_extract.py — extract BEAST2 inline alignments (e1.xml one-hot, e3a.xml u2-bin)
# and write TNT-format matrices for parsimony analysis (E4).
import re, io, os

def extract(xml_path):
    seqs = []
    with io.open(xml_path, encoding="utf-8") as f:
        for line in f:
            m = re.search(r'<sequence[^>]*taxon="([^"]+)"[^>]*value="([^"]+)"', line)
            if m:
                seqs.append((m.group(1), m.group(2).strip()))
    return seqs

def write_tnt(seqs, out_path, comment):
    ntax = len(seqs)
    nchar = len(seqs[0][1])
    assert all(len(s) == nchar for _, s in seqs), "ragged matrix"
    states = set("".join(s for _, s in seqs))
    with io.open(out_path, "w", encoding="ascii", newline="\n") as f:
        f.write("proc/;\n")
        f.write("cdata %s;\n" % os.path.basename(out_path))
        f.write("fcl %s;\n" % "".join(sorted(states)))
        f.write("%d %d\n" % (ntax, nchar))
        for name, s in seqs:
            safe = name.replace(" ", "_").replace("/", "-")
            f.write("%s %s\n" % (safe, s))
        f.write("end;\n")
    print("%s: %d taxa x %d chars, states=%s" % (out_path, ntax, nchar, "".join(sorted(states))))

os.chdir(os.path.dirname(os.path.abspath(__file__)))
e1 = extract("_exp/e1.xml")
e3a = extract("_exp/e3a.xml")
write_tnt(e1, "../e4_parsimony/e4a_onehot.tnt", "one-hot lexical 1018 binary")
write_tnt(e3a, "../e4_parsimony/e4b_u2bin.tnt", "u2 binarized v>=0.5")
# sanity: rhyme-book rows in e3a
for name, s in e3a:
    if "601" in name or "1324" in name or "Qieyun" in name or "Yinyun" in name:
        print("rhyme row:", name, "allzero=", set(s) == {"0"}, "sum=", s.count("1"))
