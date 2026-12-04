# bw07: Qwen2.5-7B decode with NESL (Chapter "bw07_decode")

These files are copied here so that the code the chapter discusses lives in the
book's repository. The NESL compiler and the VCODE runtime (`vx-cpp`,
`rt-cpp/kernels_cuda.cu`) are in the separate `nesl` repository and are not
copied.

| File | Origin | Role |
|---|---|---|
| `qwen50.nesl`, `qwen.nesl`, `drv_qwen50.nesl`, `drv_qwen.nesl` | nesl `kbench/nesl/` @ 30e4dd8 | the model (about fifty lines) and its drivers |
| `prep.py` | nesl `kbench/llm/prep.py` @ 30e4dd8 | manifest, quantization, tokenizer |
| `cmp_full.sh`, `cmp_tail.sh` | GB10 `~/ozk/` | the NESL vs Ollama comparison tables of the chapter |
| `cmp_table.sh`, `cmp_g3.sh`, `cmp_g4.sh`, `ab.sh`, `abg.sh`, `pqbench.sh` | GB10 `~/ozk/` | earlier comparison and A/B runs used while writing |
| `nsys_tikz.py` | GB10 `~/ozk/book_nsys/` | draws the prefill timelines from the nsys SQLite exports |

The scripts refer to the GB10 paths they ran in (`~/nesl-graph`, `~/ozk`,
`~/mojo_cmp/gpu.lock`, the Hugging Face cache); adjust them to your checkout.
