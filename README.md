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


## Reproducing the paper's workflow

**Input data.** UK Biobank phased haplotype callset, one VCF per autosome (`ukb_hap_chr<N>.vcf.gz`), with UK Biobank's standard sample QC and the phasing provided by UKB.

Steps below are shown for one chromosome (Chr2).

**Error smoothing of the UKB phased VCFs**

```bash
p-smoother --input ukb_hap_chr2.vcf.gz --output chr2.smooth.vcf.gz
```

**Per-site genetic map** — [DeCODE sex-averaged recombination map, supplementary data S3 from Halldorsson et al. 2019, *Science*](https://www.science.org/doi/10.1126/science.aau1043) (file `aau1043_datas3.gz`, columns `Chr Begin End cMperMb cM`, GRCh38). Lift it over to hg19 first if your VCFs are hg19 (UCSC `liftOver`), then interpolate to each VCF site:

```bash
python3 match_maps.py chr2.smooth.vcf.gz aau1043_datas3_hg19.gz chr2 > chr2.map
```

**Haplotype blocks**

```bash
./bin/cPBWT --readVcf chr2.smooth.vcf.gz --map chr2.map \
            --writeTo chr2_L2_W500 --length 2 --width 500
```

**SLAB max cliques** (set `--threads` to the number of cores to use)

```bash
./bin/SLAB mc --vcf chr2.smooth.vcf.gz \
              --blocks chr2_L2_W500.blocks \
              --ranks  chr2_L2_W500.ippa \
              --w-cc 500 --lm g --l-cc 1.0 --length 1.0 \
              --threads 256 --output chr2_slab
```

**hap-IBD (pairwise IBD rates)**

```bash
java -jar hap-ibd.jar gt=chr2.smooth.vcf.gz map=chr2.map \
                      out=chr2_hapibd min-seed=2.0 min-output=2.0
```

**iHS (selscan v3.0.1) and normalization**

```bash
selscan --ihs --vcf chr2.smooth.vcf.gz --map chr2.map --out chr2 --threads 50
norm --ihs --files chr2.ihs.out chr3.ihs.out chr6.ihs.out --bp-win --winsize 100000
```
