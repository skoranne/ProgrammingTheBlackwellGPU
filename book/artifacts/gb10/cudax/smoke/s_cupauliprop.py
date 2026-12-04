import cuquantum.bindings.cupauliprop as cpp
h = cpp.create(); v = cpp.get_version(); cpp.destroy(h)
print("cuPauliProp", "PASS", v, "handle create/destroy")
