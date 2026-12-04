import cvcuda, cupy as cp
img = (cp.arange(64*64*3) % 256).astype(cp.uint8).reshape(1, 64, 64, 3)
t = cvcuda.as_tensor(img, "NHWC"); r = cvcuda.resize(t, (1, 32, 32, 3), cvcuda.Interp.LINEAR); g = cvcuda.cvtcolor(t, cvcuda.ColorConversion.RGB2GRAY)
o = cp.asarray(r.cuda()); og = cp.asarray(g.cuda())
print("CV-CUDA", "PASS" if o.shape == (1, 32, 32, 3) and og.shape[-1] == 1 else "FAIL", cvcuda.__version__, "resize 64->32 + RGB2GRAY")
