"""Scan manuscript prose for the patterns the writing skills name.

    python check_prose.py _paper_all.json

Reports every match with its context, plus sentence-length variation, which is the
one signal a pattern list cannot carry: model prose runs to even medium-length
sentences, human technical writing does not.
"""
import json, re, statistics, sys
from pathlib import Path

EM, EN = chr(8212), chr(8211)
PATTERNS = [
    ("not-X-but-Y, one sentence", r"\bnot (just|only|merely)\b[^.]{0,80}?\bbut\b"),
    ("not-X-but-Y, split",        r"\b(is|are|was|were|does|do) not [^.]{0,60}\.\s+(It|They|That) (is|are|means)\b"),
    ("one-line closer",           r"(?:^|\.\s)(That (is|was) the real [a-z]+\.|That distinction matters\.|Read that again\.)"),
    ("deep-sounding saying",      r"\b(the real question is|at its core|what really matters|the heart of the matter|the architecture of|the currency of)\b"),
    ("staged run-up",             r"\b(Let us (dive|explore)|Here is what you need|Without further ado|Here is the thing)\b"),
    ("arguing with no one",       r"\b(To be clear|Don.t get me wrong|One might be tempted|A tempting approach|It would be easy to just)\b"),
    ("copula avoidance",          r"\b(serves as|stands as|functions as|boasts|showcases)\b"),
    ("inflated significance",     r"\b(underscor\w+|pivotal|crucial|testament|indelible|lasting legacy|paving the way)\b"),
    ("AI vocabulary",             r"\b(delve|leverage|seamless\w*|tapestry|vibrant|cutting-edge|meticulous\w*|garner)\b"),
    ("trailing participle",       r",\s+(highlighting|underscoring|emphasiz\w+|reflecting|showcasing)\b"),
    ("vague attribution",         r"\b(researchers have shown|studies suggest|experts (agree|argue)|it is believed that)\b"),
    ("sales language",            r"\b(groundbreaking|renowned|state-of-the-art|comprehensive framework|robust solution)\b"),
    ("writing about the document", r"\b(the table below|this section is organi[sz]ed)\b"),
    ("knowledge-limit hedge",     r"\b(as of this writing|based on available information)\b"),
    ("stacked qualifiers",        r"\b(could potentially|might arguably|may possibly|it is also possible that)\b"),
    ("dash as connector",         "(?<![0-9])[" + EM + EN + "](?![0-9])"),
]

def prose(blocks):
    for b in blocks:
        if b["t"] in ("p", "figcap"):
            yield b["x"]
        elif b["t"] == "table":
            yield b["cap"]

def main(path):
    blocks = json.loads(Path(path).read_text(encoding="utf-8"))
    texts = list(prose(blocks))
    total = 0
    for name, pat in PATTERNS:
        hits = [(t, m) for t in texts for m in re.finditer(pat, t, flags=re.I)]
        total += len(hits)
        print("%-30s %3d" % (name, len(hits)))
        for t, m in hits:
            print("      ...%s..." % t[max(0, m.start() - 55):m.end() + 30])
    print("-" * 36)
    print("%-30s %3d" % ("total", total))
    lens = [len(s.split()) for t in texts
            for s in re.split(r"(?<=[.])\s+", t) if len(s.split()) > 2]
    print("\n%d sentences, mean %.1f words, sd %.1f, range %d to %d"
          % (len(lens), statistics.mean(lens), statistics.pstdev(lens), min(lens), max(lens)))
    print("sd below about 6 would suggest the even rhythm of model prose.")
    return 1 if total else 0

if __name__ == "__main__":
    import os
    target = sys.argv[1] if len(sys.argv) > 1 else "_paper_all.json"
    if not os.path.exists(target):
        sys.exit(f"usage: check_prose.py <manuscript blocks .json>\n"
                 f"  {target} is not here. The manuscript itself is not tracked in this\n"
                 f"  repository (see .gitignore); point this at your own copy.")
    sys.exit(main(target))
