"""The references of the paper, out of the literature reviews:
tex/references.bib.

    python3 references.py

The reviews (literature/*.md) hold a BibTeX list each, with a note on how
far every source was read. Those that the text cites are copied from them
without that note. What the reviews do not hold is written out below.
"""

import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, "tex")

MORE = r"""
@article{bobylev1975,
  author  = {Bobylev, A. V.},
  title   = {The method of the {Fourier} transform in the theory of the {Boltzmann} equation for {Maxwell} molecules},
  journal = {Doklady Akademii Nauk SSSR},
  volume  = {225},
  pages   = {1041--1044},
  year    = {1975}
}

@article{bobylev1976,
  author  = {Bobylev, A. V.},
  title   = {Exact solutions of the {Boltzmann} equation},
  journal = {Soviet Physics Doklady},
  volume  = {20},
  pages   = {820--822},
  year    = {1976}
}

@article{krook1976,
  author  = {Krook, M. and Wu, T. T.},
  title   = {Formation of {Maxwellian} tails},
  journal = {Physical Review Letters},
  volume  = {36},
  pages   = {1107--1109},
  year    = {1976}
}

@article{krook1977,
  author  = {Krook, M. and Wu, T. T.},
  title   = {Exact solutions of the {Boltzmann} equation},
  journal = {The Physics of Fluids},
  volume  = {20},
  pages   = {1589--1595},
  year    = {1977}
}

@article{gabetta1995,
  author  = {Gabetta, G. and Toscani, G. and Wennberg, B.},
  title   = {Metrics for probability distributions and the trend to equilibrium for solutions of the {Boltzmann} equation},
  journal = {Journal of Statistical Physics},
  volume  = {81},
  pages   = {901--934},
  year    = {1995}
}

@article{jager2009,
  author  = {J{\"a}ger, Benjamin and Hellmann, Robert and Bich, Eckard and Vogel, Eckhard},
  title   = {Ab initio pair potential energy curve for the argon atom pair and thermophysical properties of the dilute argon gas. {I}. {Argon}--argon interatomic potential and rovibrational spectra},
  journal = {Molecular Physics},
  volume  = {107},
  pages   = {2181--2188},
  year    = {2009}
}

@inproceedings{salmon2011,
  author    = {Salmon, John K. and Moraes, Mark A. and Dror, Ron O. and Shaw, David E.},
  title     = {Parallel random numbers: as easy as 1, 2, 3},
  booktitle = {Proceedings of the International Conference for High Performance Computing, Networking, Storage and Analysis},
  year      = {2011}
}

@article{luby1988,
  author  = {Luby, Michael and Rackoff, Charles},
  title   = {How to construct pseudorandom permutations from pseudorandom functions},
  journal = {SIAM Journal on Computing},
  volume  = {17},
  pages   = {373--386},
  year    = {1988}
}

@book{hirschfelder1954,
  author    = {Hirschfelder, Joseph O. and Curtiss, Charles F. and Bird, R. Byron},
  title     = {Molecular Theory of Gases and Liquids},
  publisher = {Wiley},
  address   = {New York},
  year      = {1954}
}

@book{chapman1970,
  author    = {Chapman, Sydney and Cowling, T. G.},
  title     = {The Mathematical Theory of Non-Uniform Gases},
  edition   = {Third},
  publisher = {Cambridge University Press},
  address   = {Cambridge},
  year      = {1970}
}
"""


def entries():
    """Every entry of the reviews by its key in small letters."""
    out = {}
    folder = os.path.join(HERE, "literature")
    for name in sorted(os.listdir(folder)):
        if not name.endswith(".md"):
            continue
        with open(os.path.join(folder, name)) as f:
            text = f.read()
        for start in re.finditer(r"^@\w+\{([^,\s]+),", text, re.M):
            depth, at = 0, start.start()
            while True:
                at += 1
                depth += {"{": 1, "}": -1}.get(text[at], 0)
                if depth == 0 and text[at] == "}":
                    break
            out.setdefault(start.group(1).lower(), []).append(text[start.start() : at + 1])
    return out


def without_the_note(entry):
    """An entry without what was written of how far it was read."""
    out, at = "", 0
    for found in re.finditer(r",?\s*\bnote\s*=\s*\{", entry):
        depth, end = 1, found.end()
        while depth:
            depth += {"{": 1, "}": -1}.get(entry[end], 0)
            end += 1
        out += entry[at : found.start()]
        at = end
    return out + entry[at:]


def cited():
    keys = set()
    for folder, _, names in os.walk(TEX):
        for name in names:
            if name.endswith(".tex"):
                with open(os.path.join(folder, name)) as f:
                    for group in re.findall(r"\\cite[a-z]*\*?(?:\[[^\]]*\])*\{([^}]*)\}", f.read()):
                        keys.update(k.strip() for k in group.split(","))
    return keys


def main():
    every = entries()
    own = {m.group(1).lower() for m in re.finditer(r"^@\w+\{([^,\s]+),", MORE, re.M)}
    out, missing = [], []
    for key in sorted(cited(), key=str.lower):
        if key.lower() in own:
            continue
        if key.lower() not in every:
            missing.append(key)
            continue
        entry = without_the_note(every[key.lower()][0])
        out.append(re.sub(r"^(@\w+\{)[^,\s]+", lambda m: m.group(1) + key, entry))
    with open(os.path.join(TEX, "references.bib"), "w") as f:
        f.write("% Written by paper/references.py. Do not edit.\n\n" + "\n\n".join(out) + "\n" + MORE)
    print("%d references from the reviews, %d written out" % (len(out), len(own)))
    if missing:
        raise SystemExit("not in the reviews: " + ", ".join(missing))


if __name__ == "__main__":
    main()
