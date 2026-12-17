import io, sys
def fix(path, pairs):
    s = io.open(path, encoding="utf-8").read()
    for a, b in pairs:
        n = s.count(a)
        if n != 1:
            sys.exit("%s: %d matches for: %s" % (path, n, a[:90]))
        s = s.replace(a, b)
    io.open(path, "w", encoding="utf-8").write(s)
