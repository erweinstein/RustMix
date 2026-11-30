# Reader for SuperMix's .ss3 spreadsheet files (record stream after a 20-byte header).
# Records: u16 type, u16 total length (incl. 4-byte header), payload.
#   0x37 numeric cell: u16 0, u32 col (1-based), u32 row (1-based), f64 value
#   0x38 text cell:    u16 0, u32 col, u32 row (0 = column header "(A)_Name"), NUL-terminated text
#   0x5b, 0x60: per-column display settings (width, format), col 0 = sheet-wide
import struct, sys, re
def read_ss3(path):
    b = open(path, 'rb').read()
    hdr = struct.unpack_from('<4sHHIII', b, 0)
    i = 0x14; names = {}; cells = {}; other = []
    while i + 4 <= len(b):
        t, l = struct.unpack_from('<HH', b, i); p = b[i + 4:i + l]
        if l < 4: raise ValueError(f'bad record at {i:#x}')
        if t == 0x37:
            _, c, r, v = struct.unpack_from('<HIId', p, 0); cells[(r, c)] = v
        elif t == 0x38:
            _, c, r = struct.unpack_from('<HII', p, 0); s = p[10:].split(b'\0')[0].decode('latin-1')
            if r == 0: names[c] = re.sub(r'^\([A-Z]+\)_', '', s)
            else: cells[(r, c)] = s
        else: other.append((t, p))
        i += l
    nc = max([c for _, c in cells] + list(names) + [0]); nr = max([r for r, _ in cells] + [0])
    cols = [names.get(c, f'V{c}') for c in range(1, nc + 1)]
    rows = [[cells.get((r, c)) for c in range(1, nc + 1)] for r in range(1, nr + 1)]
    return hdr, cols, rows, other
if __name__ == '__main__':
    hdr, cols, rows, other = read_ss3(sys.argv[1])
    print(hdr, len(cols), len(rows)); print(cols)
    for r in rows[:3]: print(r)
