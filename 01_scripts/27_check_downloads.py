for f in ["00_raw_data/whataroa_20261104.fasta", "00_raw_data/aura_20261104.fasta"]:
    n, L, name = 0, 0, None
    for line in open(f):
        if line.startswith(">"):
            n += 1
            if name is None: name = line[1:].strip()
        else:
            L += len(line.strip())
    print(f, "| records:", n, "| total nt:", L, "| first header:", name)
