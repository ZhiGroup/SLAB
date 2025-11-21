# SLAB: A Sweep Line Algorithm for Finding Haplotype Block Cores

##  Overview
SLAB implements a sweep-line algorithm to identify haplotype block cores from phased genotyping-array or sequencing data.


##  Installation

### Prerequisites
- C++ compiler with C++17 support
- Make build system

### Build Instructions
```bash
git clone https://github.com/ZhiGroup/SLAB.git
cd SLAB
make
```

##  Quick Start

Step 1: Find Haplotype Blocks
```bash

./cPBWT --readVcf example/maf_0.2_chr1.vcf \
        --map example/chr1.rMap \
        --length 1 \
        --width 5 \
        --writeTo hap_blocks
```

Step 2: Find Local Cores
```bash

./SLAB lc --blocks hap_blocks.blocks \
          --ranks hap_blocks.ippa \
          --vcf example/maf_0.2_chr1.vcf \
          --output chr1_max_cliques \
          --min_genetic 0.5
```


## Example Data
Test files are located in the example/ directory and include:

- Sample VCF file
- Corresponding genetic map 



