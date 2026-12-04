"""extract_fatbin.py obj out: copy the __nv_relfatbin (or .nv_fatbin) section of a
CUDA host object, whatever its host architecture, to a file.  Plain ELF64 parsing,
so it works on aarch64 for NVIDIA's x86-64 cupo_math.cu.o (binutils objcopy refuses
a foreign-architecture object)."""
import struct, sys

data = open(sys.argv[1], "rb").read()
assert data[:4] == b"\x7fELF" and data[4] == 2, "not an ELF64 file"
shoff, = struct.unpack_from("<Q", data, 0x28)
shentsize, shnum, shstrndx = struct.unpack_from("<HHH", data, 0x3A)
def sec(i):
    name, typ, flags, addr, off, size = struct.unpack_from("<IIQQQQ", data, shoff + i * shentsize)
    return name, off, size
_, stroff, _ = sec(shstrndx)
for i in range(shnum):
    name, off, size = sec(i)
    nm = data[stroff + name: data.index(b"\0", stroff + name)].decode()
    if nm in ("__nv_relfatbin", ".nv_fatbin"):
        open(sys.argv[2], "wb").write(data[off:off + size])
        print(f"{sys.argv[1]}: {nm} {size} bytes -> {sys.argv[2]}")
        break
else:
    sys.exit("no fatbin section found")
