for r in 1 2 3; do ./pdfref/pdf_gpu 32768; ./pdfref/pdf_gpu 262144; done
OMP_NUM_THREADS=1 ./pdfref/pdf_cpu 32768
OMP_NUM_THREADS=20 ./pdfref/pdf_cpu 32768
OMP_NUM_THREADS=20 ./pdfref/pdf_cpu 262144
