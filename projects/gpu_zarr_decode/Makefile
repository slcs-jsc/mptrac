# Build decode_bench: CUDA 12.x + nvcomp 5.x, e.g.
#   make NVCC=/usr/local/cuda-12.6/bin/nvcc \
#        NVCOMP_INC=/path/to/libnvcomp/include NVCOMP_LIB=/path/to/libnvcomp/lib
NVCC       ?= nvcc
NVCOMP_INC ?= /usr/local/include
NVCOMP_LIB ?= /usr/local/lib

decode_bench: decode_bench.cu
	$(NVCC) -O3 -std=c++17 -I$(NVCOMP_INC) decode_bench.cu -o $@ \
	    -L$(NVCOMP_LIB) -lnvcomp -lcudart -Xlinker -rpath,$(NVCOMP_LIB)

clean:
	rm -f decode_bench

.PHONY: clean