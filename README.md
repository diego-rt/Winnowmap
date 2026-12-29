Winnowmap
========================================================================

> **About this fork.** It adds saved indexes to [marbl/Winnowmap](https://github.com/marbl/Winnowmap): build the index of a reference once with `-d`, and load it in later runs with the same alignments. See [Saved indexes](#saved-indexes). Everything else is the work of the Winnowmap authors, so please cite [their papers](#publications).

Winnowmap is a long-read mapping algorithm optimized for mapping ONT and PacBio reads to repetitive reference sequences. Winnowmap development began on top of [minimap2](https://github.com/lh3/minimap2/) codebase, and since then we have incorporated the following two ideas to improve mapping accuracy within repeats. 

- Winnowmap implements a novel **weighted minimizer** sampling algorithm (>=v1.0). This optimization was motivated by the need to avoid masking of frequently occurring k-mers during the seeding stage in an efficient manner, and achieve better mapping accuracy in complex repeats (e.g., long tandem repeats) of the human genome. Using weighted minimizers, Winnowmap down-weights frequently occurring k-mers, thus reducing their chance of getting selected as minimizers. Users can refer to [this paper](https://doi.org/10.1093/bioinformatics/btaa435) for more details. This idea is helpful to preserve the [theoretical guarantee](http://www.cs.toronto.edu/~wayne/research/papers/minimizers.pdf) of minimizer sampling technique, i.e., if two sequences share a substring of a specified length, then they must be guaranteed to have a matching minimizer.   

- We noticed that the highest scoring alignment doesn't necessarily correspond to correct placement of reads in repetitive regions of [T2T human chromosomes](https://github.com/nanopore-wgs-consortium/CHM13). In the presence of a non-reference allele within a repeat, a read sampled from that region could be mapped to an incorrect repeat copy because the standard pairwise sequence alignment scoring system penalizes true variants. This is also sometimes referred to as allelic bias. To address this bias, we introduced and implemented an idea of using **minimal confidently alignable substrings** (>=v2.0). These are minimal-length substrings in a read that align end-to-end to a reference with [mapping quality score](https://genome.sph.umich.edu/wiki/Mapping_Quality_Scores) above a user-specified threshold. This approach treats each read mapping as a collection of confident sub-alignments, which is more tolerant of structural variation and more sensitive to paralog-specific variants (PSVs). Our [most recent paper](https://doi.org/10.1101/2020.11.01.363887) desribes this concept and benchmarking results.    

## Compile

This is version `2.03-idx1`: [release 2.03](https://github.com/marbl/Winnowmap/releases/tag/v2.03) with saved indexes.
  ```sh
	git clone -b v2.03-idx1 https://github.com/diego-rt/Winnowmap.git
  ```
Winnowmap compilation requires C++ compiler with c++11 and openmp, which are available by default in GCC >= 4.8.
  ```sh
	cd Winnowmap
	make -j8
  ```
Expect `winnowmap` and `meryl` executables in `bin` folder.

On newer systems (glibc 2.32 or later, such as Ubuntu 22.04), the copy of meryl in release 2.03 doesn't compile, and `make` ends with an error. The `winnowmap` executable is ready by then. Install meryl separately, for example from [bioconda](https://anaconda.org/bioconda/meryl).

## Usage

For either mapping long reads or computing whole-genome alignments, Winnowmap requires pre-computing high frequency k-mers (e.g., top 0.02% most frequent) in a reference. Winnowmap uses [meryl](https://github.com/marbl/meryl) k-mer counting tool for this purpose.  

*  Mapping ONT or PacBio-hifi WGS reads
  ```sh
	meryl count k=15 output merylDB ref.fa
	meryl print greater-than distinct=0.9998 merylDB > repetitive_k15.txt

	winnowmap -W repetitive_k15.txt -ax map-ont ref.fa ont.fq.gz > output.sam  [OR]
	winnowmap -W repetitive_k15.txt -ax map-pb ref.fa hifi.fq.gz > output.sam
  ```

*  Mapping genome assemblies

  ```sh
	meryl count k=19 output merylDB asm1.fa
	meryl print greater-than distinct=0.9998 merylDB > repetitive_k19.txt

	winnowmap -W repetitive_k19.txt -ax asm20 asm1.fa asm2.fa > output.sam
  ```
  For the genome-to-genome use case, it may be useful to visualize the dot plot. This [perl script](https://github.com/marbl/MashMap/blob/master/scripts) can be used to generate a dot plot from [paf](https://github.com/lh3/miniasm/blob/master/PAF.md)-formatted output. In both usage cases, pre-computing repetitive k-mers using [meryl](https://github.com/marbl/meryl) is quite fast, e.g., it typically takes 2-3 minutes for the human genome reference.

## Saved indexes

Winnowmap normally builds the index of the reference again in every run. For a human genome that takes about a minute, but for larger genomes, or many small jobs against the same reference, it can take longer than the mapping.

### Usage

Save the index once with `-d`, then give the file instead of the reference:
  ```sh
	meryl count k=15 output merylDB ref.fa
	meryl print greater-than distinct=0.9998 merylDB > repetitive_k15.txt

	winnowmap -x map-pb -W repetitive_k15.txt -I 100G -t 8 -d ref.k15.wmi ref.fa   # once

	winnowmap -ax map-pb  -t 8 ref.k15.wmi hifi.fq.gz > hifi.sam                    # as often as needed
	winnowmap -ax map-ont -t 8 ref.k15.wmi ont.fq.gz > ont.sam
  ```
To map assemblies, use a preset such as `-x asm5` in both runs, and a list of k-mers with `k=19`. Many jobs can read the same file at the same time.

### Which options belong to which run

| Option | When saving | When loading |
|---|---|---|
| `-k`, `-w`, `-H`, or a preset (`-x`) that sets them | stored in the index | has to give the same values |
| `-W` (list of high frequency k-mers) | stored in the index | can be left out; if given, it has to be the same list |
| `-I` (bases in each part of the index) | stored in the index | leave it out |
| all others | don't change the index | use them as without a saved index |

* **`-I` matters for genomes above 4 Gb.** The default of 4G splits them into several parts, and reads are then mapped to each part separately. That changes the alignments, with and without a saved index. Give a number above the size of the genome, such as `-I 100G`, to keep it in one part.
* **Presets with the same `-k` and `-w` can share an index:**

| Presets | `-k` | `-w` |
|---|---|---|
| `map-ont`, `map-pb`, `map-pb-clr` | 15 | 50 |
| `asm5`, `asm10`, `asm20` | 19 | 50 |
| `splice` | 15 | 25 |

### When winnowmap refuses an index

It stops with an error message and exit code 1, instead of giving other alignments, if

* `-k`, `-w`, `-H`, `-W` or `-I` don't fit the index
* the file is incomplete, because the run that wrote it was interrupted or is still running, or because it wasn't copied completely
* the file was written by minimap2, or by winnowmap 2.03 or older

### Size and speed

Measured with the human genome (CHM13, 3.1 Gb), with 3 or 4 threads:

| | Index ready after | Peak memory |
|---|---|---|
| built from the sequences (`asm5`) | 68 s | 5.0 GB |
| loaded from the file | 1 to 2 s | 3.9 GB |

The file takes about 1 byte for each base of the reference (3.3 GB for `asm5`, 2.9 GB for `map-pb` and `map-ont`). Loading time depends mostly on how fast the disk is.

### Why release 2.03 couldn't do this

Release 2.03 has the option `-d`, but a run with the saved file stops with a segmentation fault ([issue 29](https://github.com/marbl/Winnowmap/issues/29)), and later versions removed the option. Winnowmap needs the list of high frequency k-mers twice: to choose the minimizers of the reference, and to choose those of each read in the same way. The file didn't contain the list. Here it does, as the Bloom filter that winnowmap uses in memory.

### Other changes

* **Length of repetitive seeds.** Winnowmap 2.03 uses an uninitialized number for it when a sequence of 10 kb or more is covered completely by confident alignments of its parts. The tag `rl:i`, and the mapping quality of a few reads, can then differ from run to run. Here the number is always 0. The alignments themselves were the same in all tests.
* **Library functions.** `mm_idx_load` and `mm_idx_dump` are no longer public. Use `mm_idx_reader_open` and `mm_idx_reader_read`.

### Tests

  ```sh
	test/saved_index.sh        # needs python3, takes 1 to 2 minutes
  ```
This checks on simulated sequences that the alignments are the same byte for byte with and without a saved index, for 10 combinations of options, and that unsuitable files are refused.

`test/compare_index.c` compares a saved index with a freshly built one, down to the position of every minimizer. How to compile and run it is explained at the top of the file.

The output was also the same for 2,000 PacBio HiFi and 1,000 ONT reads mapped to the whole human genome, some of them from centromeres and satellites.

The layout of the file is described in `src/index.c`, above `IDX_VERSION`. Files are not portable between machines with different byte orders.

## Benchmarking

When comparing Winnowmap (v1.0) to minimap2 (v2.17-r954), we observed a reduction in the mapping error-rate from 0.14% to 0.06% in the recently finished [human X chromosome](https://github.com/nanopore-wgs-consortium/CHM13), and from 3.6% to 0% within the highly repetitive X centromere (3.1 Mbp). Winnowmap improves mapping accuracy within repeats and achieves these results with sparser sampling, leading to better index compression and competitive runtimes. By avoiding masking, we show that Winnowmap maintains uniform minimizer density.

<p align="center">
<img src="https://1aaaa1f6-a-62cb3a1a-s-sites.googlegroups.com/site/chirgjain/readme-winnowmap-density.jpg?attachauth=ANoY7cost_TsHo3yjf_COK13C-JBDQIio-GCb_hNSAdMQ92aRqISg21pJsg5dMKD5yMalcAugwI5vkqf9Cdu3sVk-xBz-SkRMkuyWAk3vK06_LEF2ay1pNSzCxU6nUNywhTYb5li8moC-YzRMmJZt7r3KFvcI34IbD7rktjXAPn_5Jba86E19uXq2o6zjAEDmsfjrKxqAdbsnPL3bU8L4wHwsH9gyv6170wD7WFJ_8pfFjeWam0v2uY%3D&attredirects=0" width=400px"> <br>
Minimizer sampling density using a human X chromosome as the reference, with the centromere positioned between 58 Mbp and 61 Mbp. ‘Standard’ method refers to the classic minimizer sampling algorithm from <a href="http://www.cs.toronto.edu/~wayne/research/papers/minimizers.pdf">Roberts et al.</a>, without any masking or modification.
</p>

## Publications

- **Chirag Jain, Arang Rhie, Nancy Hansen, Sergey Koren and Adam Phillippy**. "[A long read mapping method for highly repetitive reference sequences](https://doi.org/10.1101/2020.11.01.363887)". *BioRxiv*, 2020.
- **Chirag Jain, Arang Rhie, Haowen Zhang, Chaudia Chu, Brian Walenz, Sergey Koren and Adam Phillippy**. "[Weighted minimizer sampling improves long read mapping](https://doi.org/10.1093/bioinformatics/btaa435)". *Bioinformatics (ISMB proceedings)*, 2020.
