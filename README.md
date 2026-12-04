# HiCapTools

## What is HiCapTools?

HiCapTools (Probe Design and Proximity Detection) is a software package
that can design sequence capture probes for targeted chromosome capture
applications and analyze sequencing output to detect proximities between
fragments. It is packaged into two modules : `ProbeDesigner` and
`ProximityDetector`. `ProbeDesigner` can design sequence capture probes for
sequences of interest. `ProximityDetector` takes mapped and processed
targeted Hi-C data and detects proximities between probes and rest of
the genome.

### What's new in v1.4.0

- **Pooled calling** (`Pooled Calling = Yes`): calls promoter–distal interactions per *condition*, either replicates pooled together or a single sample on its own, with p values taken directly from the negative-control probes. See [Pooled calling](#pooled-calling).
- **Empirical negative-control p values** for the standard probe-distal output (`PValueMethod = EmpiricalNC`). The original normal approximation is kept as the default.
- **pairtools input**: `ProximityDetector` reads `.pairs` / `.pairs.gz` files as well as BAM files.
- **`scripts/merge_pooled.py`** combines per-chromosome runs into one genome-wide result.

## Citing HiCapTools

 Please cite the following paper if you use HiCapTools in a publication!
 
**HiCapTools: A Software Suite for Probe Design and Proximity Detection for Targeted Chromosome Conformation Capture Applications** Anandashankar Anil, Rapolas Spalinskas, Örjan Åkerborg, Pelin Sahlén. *Bioinformatics*, 2017, doi:10.1093/bioinformatics/btx625

```
@article{doi:10.1093/bioinformatics/btx625,
author = {Anil, Anandashankar and Spalinskas, Rapolas and Åkerborg, Örjan and Sahlén, Pelin},
title = {HiCapTools: A Software Suite for Probe Design and Proximity Detection for Targeted Chromosome Conformation Capture Applications},
journal = {Bioinformatics},
pages = {btx625},
year = {2017},
doi = {10.1093/bioinformatics/btx625},
URL = { + http://dx.doi.org/10.1093/bioinformatics/btx625},
eprint = {/oup/backfile/content_public/journal/bioinformatics/pap/10.1093_bioinformatics_btx625/1/btx625.pdf}
}
```

Table of Contents
=================

   * [HiCapTools](#hicaptools)
      * [What is HiCapTools?](#what-is-hicaptools)
      * [How to Compile HiCapTools?](#how-to-compile-hicaptools)
      * [How to Run HiCapTools?](#how-to-run-hicaptools)
         * [Running the ProbeDesigner](#running-the-probedesigner)
            * [Required Arguments](#required-arguments)
            * [Optional Arguments](#optional-arguments)
            * [Required Inputs](#required-inputs)
               * [1. Base Config](#1-base-config)
               * [2. Negative Control Probe Design](#2-negative-control-probe-design)
         * [Running the ProximityDetector](#running-the-proximitydetector)
            * [Required Arguments](#required-arguments-1)
            * [Optional Arguments](#optional-arguments-1)
            * [Required Inputs](#required-inputs-1)
               * [I. configFile.txt](#i-configfiletxt)
               * [II. ExperimentFile.txt](#ii-experimentfiletxt)
            * [Pooled calling](#pooled-calling)
       * [File Formats](#file-formats)
            * [Input Files](#input-files)
               * [Transcript Files](#transcript-files)
               * [SNV Files](#snv-files)
               * [Forbidden regulatory regions File](#forbidden-regulatory-regions-file)
               * [Probe File](#probe-file)
               * [Negative control region File](#negative-control-region-file)
               * [Experiment File](#experiment-file)
            * [Output Files](#output-files)
               * [I. ProbeDesigner](#i-probedesigner)
               * [II. ProximityDetector](#ii-proximitydetector)
               * [III. Common](#iii-common)
       * [References and Acknowledgements](#references-and-acknowledgements)

## How to Compile HiCapTools?

### Download from GitHub

Clone the current version:

```bash
git clone --depth 1 https://github.com/sahlenlab/HiCapTools.git
cd HiCapTools
```

To update an existing Git checkout later:

```bash
git pull --ff-only
```

### Dependencies

- C++11-compliant compiler (GCC 4.9 or newer)
- CMake 3.10 or newer
- BamTools
- Boost headers (installed as a system package or environment module)
- zlib

Boost is intentionally not included in the repository.

### Configure and Build

Make the compiler, CMake, Boost, and zlib available in your environment, then
configure a Release build:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
```

Compile using the available CPU cores:

```bash
cmake --build build --parallel
```

HiCapTools first looks for a system BamTools installation and otherwise uses
the library supplied in `bamtools`. If dependencies are installed in custom
locations, provide them when configuring:

```bash
cmake -S . -B build \
    -DCMAKE_BUILD_TYPE=Release \
    -DBOOST_INCLUDE_DIR=/path/to/boost/include \
    -DBAMTOOLS_INCLUDE_DIR=/path/to/bamtools/include \
    -DBAMTOOLS_LIBRARY=/path/to/libbamtools
```

### Verify the Installation

The build writes the executable to `bin/HiCapTools`. No separate installation
step is required. Display the command-line usage with:

```bash
./bin/HiCapTools
```

Run a module with:

```bash
./bin/HiCapTools <option> [arguments]
```

## How to Run HiCapTools?

HiCapTools is run with the following command

```bash
./bin/HiCapTools <option> [arguments]
```

The options are `ProbeDesigner` and `ProximityDetector`.

### Running the ProbeDesigner

To use the probe designer, run HiCapTools with the `ProbeDesigner` option.

#### Required Arguments

| Argument(s)  | Values | Summary |
| ------------- | ------------- |------------- |
| -o <BR /> --option  | FeatureProbes <BR /> NegativeControls | either ’FeatureProbes’ or ’NegativeControls’. With ‘FeatureProbes’, ProbeDesigner create probes targeting Features for chromosomes. The '-c' argument is required with the 'FeatureProbes' option. With ‘NegativeControls’, ProbeDesigner creates negative control probes for all chromosomes. The '-c' argument is not required with the 'NegativeControls' option.|


#### Optional Arguments

| Argument(s)  | Values | Summary |
| ------------- | ------------- |------------- |
| -c <BR /> --chr  | chrN <BR /> chrAll | chromosome for which Probes are to be designed in the format ’chrN’ where N <BR />is chromosome number. To design probes for all chromosomes at once use ’chrAll’ |
| -config  | file path | the path to the new config file, if changed from the default name and location in bin/config directory |



#### Required Inputs

To run the HiCapTools `ProbeDesigner`, the ’ProbeConfig.txt’ file in the bin/config directory must be present and its fields populated. The fields of the ’ProbeConfig.txt’ file are divided into two categories - ’Base Config’ fields and ’Negative Control Probe Design’ fields. For certain required parameters, the given default values will be used if the the parameter value is left empty. Both 'Base Config' parameters and 'Negative Control Probe Design' parameters should be filled while designing negative control probes.

##### 1. Base Config

- Base File Name *(STRING:REQUIRED)* :   The name with which the output file names will start.

- Digested Genome File *(STRING: OPTIONAL)* :   The file path to the Genome digest file. The digest file should be in the HiCUP_digester output format. If this field is left empty, the genome digest will be generated from the fasta file by HiCapTools. 

- RE cut site motif *(STRING: REQUIRED)* :   The cut site motif of the restriction enzyme used to digest the genome. It should be given in the format ’X^XXX,EnzymeName’ with the cut site indicated by a ’^’. E.g. ^GATC,MboI; A^AGCTT,HindIII

- Genome assembly *(STRING: REQUIRED)* :   The genome assembly build version of the reference genome that is used to map the pairs. It should be in the format ’buildVersion,source’. Eg. hg19,UCSC

- Transcript List File *(STRING: OPTIONAL/REQUIRED)* :   The path to the file containing the list of transcripts in the genome for which Feature probes are to be created. Either Transcript List file or SNV List file is required. Both files can be used together. The file should be in the BED detail 6+2 file format as described in the [File Formats](#file-formats) section. 

- SNV List File *(STRING: OPTIONAL/REQUIRED)* :   The path to the file containing the list of Single Nucleotide Variants in the genome for which Feature probes are to be created. Either Transcript List file or SNV List file is required. Both files can be used together. The file must be in the BED detail 6+2 file format as described in the [File Formats](#file-formats) section

- Repeat File *(STRING: OPTIONAL)* :   The path to the text file containing repeat regions. The field is to be left empty if not used. The repeat file for hg19 can be downloaded from the following link http://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/rmsk.txt.gz . Please note that this is a large file (~430MB)

- Mappability File *(STRING: OPTIONAL)* :   The path to the file containing mappability information in the bigWig format(.bw). The field is to be left empty if not used. Mappability files for hg19 can be downloaded from the following link http://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeMapability/ Please note that this is a large file (>200MB)

- bigWigSummary executable path *(STRING: OPTIONAL)* :   The file path to the bigWigSummary executable. The executable for linux x86_64 included in the package in the bin directory and its path is entered by default.

- Probe Length *(INTEGER: REQUIRED)* :   The required length of a probe in the current design. The default probe length of 120 base pairs is used if the field is left empty. The probe length should ideally be between 50 and 1000 base pairs.

- Minimum distance between Probes *(INTEGER: REQUIRED)* : The minimum distance between two Probes allowed in the current design. The default value, which will be used if the field is left empty, is 1000 base pairs.

- Minimum distance between Feature and Probe *(INTEGER: REQUIRED)* : The minimum distance allowed between a Feature and its probe(s) in the current design. The recommended and default value is 300 base pairs.

- Maximum distance from Probe to feature start (TSS if the feature is transcript)  *(INTEGER: REQUIRED)* : The maximum distance allowed from a Probe to the TSS of the promoter it targets. The default value of 2500 base pairs is used if the field is left empty.

- Cluster Promoters *(INTEGER: REQUIRED)* :   If the distance between alternative promoters of the same transcript is less than the value given here, they will be clustered. The default value of 3000 base pairs is used if the field is left empty.

- Extent of Repeat Overlaps *(INTEGER: OPTIONAL)* :   The number of allowed repeat elements within a probe. The default value of 6 is used if the field is left empty.

- Mappability Threshold *(FLOAT: OPTIONAL)* :   The mappability threshold. The default value of 0.7 is used if the field is left empty. The range of values of mappability is between 0 and 1.

- Fasta File *(STRING: REQUIRED)* :   The path to the fasta file containing the genomic sequence.

- Fasta Index File *(STRING: OPTIONAL/REQUIRED)* :   The path to the index file(.fai) for the above fasta file. The index file is required and this field can be left empty only if the index has the same name and is present in the same directory as the fasta file.  


##### 2. Negative Control Probe Design

- Transcript File for Negative Controls *(STRING: REQUIRED)* : The path to the file containing the list of all transcripts in the genome used. The Transcript file is required for creating Negative Control Probes. The file should be in the transcript file format for negative control probes as described in the [File Formats](#file-formats) section.

- Number of Intergenic Negative control fragments *(INTEGER: OPTIONAL)* :   The number of intergenic negative control fragments to place probes. Empty field will be taken as zero. Two probes will be placed on each negative control fragment.

- Number of Intronic Negative control fragments *(INTEGER: OPTIONAL)* :   The number of intronic negative control fragments to place probes. Empty field will be taken as zero. Two probes will be placed on each negative control fragment.

- Number of Exonic Negative control fragments *(INTEGER: OPTIONAL)* :   The number of exonic negative control fragments to place probes. Empty field will be taken as zero. Two probes will be placed on each negative control fragment.

- Minimum distance to a known promoter for negative control probes *(INTEGER: OPTIONAL)* : The minimum distance around a promoter in which negative control probes will not be placed. The recommended value is 50000 base pairs(default) or higher. The default value will be used if field is empty.

- Minimum distance to a known gene for intergenic negative control probes *(INTEGER: OPTIONAL)* : The minimum distance around a gene in which intergenic negative control probes will not be placed. The recommended value is 50000 base pairs(default) or higher. The default value will be used if field is empty.

- Use user provided forbidden regions? *(STRING: OPTIONAL)* :   The option to add extra genomic regions (such as known regulatory elements) which are to be avoided in the placement of negative control probes. The value must be Yes or No. Empty field will be taken as No.

- User provided forbidden regions File *(STRING: OPTIONAL/REQUIRED)* : The path to the file in BED format which contains the extra regulatory regions to be avoided in the design of negative control probes. This field should be populated if above option is Yes. 

- Minimum distance to any user provided forbidden regions *(INTEGER: OPTIONAL)* : The minimum distance around the provided regulatory regions in which negative control probes will not be designed. The recommended value is 50000 base pairs(default) or higher. The default value will be used if field is empty.


### Running the ProximityDetector

To use the proximity detector, run HiCapTools with the `ProximityDetector` option.

#### Required Arguments

| Argument(s)  | Values | Summary |
| ------------- | ------------- |------------- |
| -m <BR /> --outputmode  | ComputeStatsOnly <BR /> PrintProximities | either ’ComputeStatsOnly’ or ’PrintProximities’. With ‘ComputeStatsOnly’, ProximityDetector computes the number of reads in the input bam files and only calculates the numbers of reads overlapping Probes in different cases. With ‘PrintProximities’, it also outputs the Proximities calculated. 'ComputeStatsOnly' does not require the '-c' or the '-p' arguments|

#### Optional Arguments

| Argument(s)  | Values | Summary |
| ------------- | ------------- |------------- |
| -p <BR /> --proximitytype | Neg<BR /> NonNeg <BR /> Both | Value must be ’Neg’, ’NonNeg’ or ’Both’. With ‘Neg’, `ProximityDetector` will output only negative control Probe interactions, while with ‘NonNeg’ it outputs only feature Probe interactions and with ’Both’ it outputs both. HiCapTools will ouptut proximities for negative control probes for all chromosomes when 'Neg' is used and the '-c' argument is not required. |
| -c <BR /> --chr  | chrN <BR /> chrAll | chromosome for which Proximities are to be found in the format ’chrN' where N is chromosome number. To detect proximities for all chromosomes at once use ’chrAll’. Note that it is assumed that the sequences are mapped on a UCSC assembly such as hg19 or mm10. This argument is required when '-p' is either 'NonNeg' or 'Both' |
| -config  | file path | the path to the new config file, if changed from the default name and location in bin/config directory |

#### Required Inputs

To run the HiCapTools `ProximityDetector`, the ’configFile.txt’ file and the ‘ExperimentFile.txt’ in the bin/config directory must be present and its fields populated. The fields of these files are described below.

##### I. configFile.txt

- Experiment File Name Path *(STRING REQUIRED)* :   The path to the ‘ExperimentFile.txt’. The default path points to location of the ExperimentFile in HiCapTools. Change the path only if Experiment file is moved to another location.

- Minimum Number of Supporting Pairs *(INTEGER: REQUIRED)* :   The minimum number of supporting pairs to call a proximity. The default value is 2, used if the field is left empty.

- Minimum Junction Distance *(INTEGER: REQUIRED)* :   The value for the minimum junction distance to call a proximity. The default value is 1000, used if the field is left empty.

- Padding *(INTEGER: REQUIRED)* :   The number of base pairs around a probe that will be taken into account while deciding overlap. The default value is 500 base pairs, used if the field is left empty.

- Read Length *(INTEGER: REQUIRED)* :  The sequence read length. The default value is 80, used if the field is left empty.

- Base File Name *(STRING: REQUIRED)* :   The name with which the output file names will start.

- Calculate p_values *(STRING: REQUIRED)* :   Option to calculate p values based on proximity profile of negative control probes. Its value must be either ‘Yes’ or ‘No’. Negative control probe and region files must be entered in ExperimentFile.txt if Calculate p_values is ‘Yes’.

- Bin Size for Probe-Distal *(INTEGER: REQUIRED)* :   The distance bin size for averaging probe-distal proximities of negative probes. The default value is 1000 base pairs, used if the field is left empty.

- Window Size for Probe-Distal *(INTEGER: REQUIRED)* :   The window size for probe-distal proximity bins over which the rolling mean and standard deviation are calculated for smoothing. The default value is 101 bins, used if the field is left empty.

- Bin Size for Probe-Probe *(INTEGER: REQUIRED)* :   The distance bin size for averaging probe-probe proximities of negative probes. The default value is 20000 base pairs, used if the field is left empty.

- Window Size for Probe-Probe *(INTEGER: REQUIRED)* :   The window size for probe-probe proximity bins over which the rolling mean and standard deviation are calculated for smoothing. The default value is 3 bins, used if the field is left empty.

- PValueMethod *(STRING: OPTIONAL)* :   How p values are computed from the negative control (NC) probes. `Normal` (default, original behaviour): p = 1 - Φ((count − NC mean) / NC SD) for the distance bin. `EmpiricalNC`: p = (number of NC contacts at that distance with at least this count + 1) / (number of NC contacts at that distance + 1), using the non-zero NC counts of the same experiment pooled over the same window used for smoothing (bins below 25 kb: the bin itself; beyond: ± Window Size / 2 bins). NC counts are skewed and discrete, so the normal approximation is anti-conservative (for NC probes themselves, p < 0.001 is reached 5-23× more often than 0.1 %); the empirical p value keeps the negative-control logic (correct only for the number of samples) with a correctly calibrated tail. A file `<experiment>.<assembly>.Probe_Distal.EmpiricalNC.<time>.txt` reports the pooled NC distribution per bin.

- Blacklist File *(STRING: OPTIONAL)* :   Path to a tab-delimited BED file of regions to exclude. An interaction is omitted from the proximity outputs when either reported anchor overlaps a blacklist interval. Leave this field empty to disable filtering.

- Pooled Calling *(STRING: OPTIONAL)* :   Set to `Yes` to add pooled probe-distal calling (needs `Calculate p_values = Yes`; ignored with `-p Neg`). Default `No`. How it works, an example and the outputs are described under [Pooled calling](#pooled-calling); the settings below only apply when it is switched on.

- Condition *(STRING: OPTIONAL, repeatable)* :   One line per condition: `Condition=name:exp1,exp2` pools the named experiments (names as in ExperimentFile.txt), and `Condition=name:exp1,exp2:N` also gives that condition its own read-pair threshold N. Without Condition lines each experiment is called on its own. An experiment can be in several conditions, so pooled and single-sample calls come out of one run.

- Unit Size *(INTEGER: OPTIONAL)* :   Restriction fragments per other-end unit. Default 4.

- Min Pairs Single *(INTEGER: OPTIONAL)* :   Read pairs a promoter × unit needs to be tested in a single-sample condition. The same threshold decides which negative-control units enter the null. Default 4.

- Min Pairs Pooled *(INTEGER: OPTIONAL)* :   Read pairs, summed over the samples, needed in a condition of two or more samples. It is not multiplied by the number of samples. Default 6; 5 is recommended for two replicates (see [Choosing the read-pair thresholds](#choosing-the-read-pair-thresholds)). The older key `Min Pooled Pairs` still works and sets both thresholds to one value.

- Pooled p threshold *(FLOAT: OPTIONAL)* :   p_empirical at or below which a tested row is called. Default 0.01.

- Pooled Background *(STRING: OPTIONAL)* :   `Promoter` (default) or `NC`: which probes' unit counts form each experiment's background.

- Pooled Null *(STRING: OPTIONAL)* :   `Distance` (default): negative-control null per distance bin, giving the same false-positive rate at every distance. `Global`: one null from all negative-control tests at 10 kb or more, which gives more long-range calls but more false positives there. `Both`: writes both p values; calls use the Distance one.

- Max Pooled Distance *(INTEGER: OPTIONAL)* :   Largest promoter–unit distance tested. Default 2000000.

- Min NC Null Size *(INTEGER: OPTIONAL)* :   Fewest negative-control tests behind an empirical p value. Where fewer are available at long range, the window is widened towards longer distances only. Default 1000.

- Generate Integrated Interactions *(STRING: OPTIONAL)* :   Set to `Yes` to produce an additional file combining probe-distal and probe-probe interactions. The default is `No` when the field is absent or empty.

##### II. ExperimentFile.txt

- Feature Probe File *(STRING: REQUIRED)* :   The path to the Feature Probe file in gff3 format described in [File Formats](#file-formats) section.

- Negative control Probe File *(STRING: OPTIONAL/REQUIRED)* :   The path to Negative Control Probe file in gff3 format. This field is required if Calculate p_values is Yes. It can be empty otherwise.

- Digested Genome File *(STRING: OPTIONAL)* :   The path to genome digest file that was used to design probes. The digest file should be in the HiCUP_digester output format. If this field is left empty, the genome digest will be generated from the fasta file by HiCapTools. 

- RE cut site motif *(STRING: OPTIONAL/REQUIRED)* :   The cut site motif of the restriction enzyme used to digest the genome. It should be given in the format ’X^XXX,EnzymeName’ with the cut site indicated by a ’^’. E.g. ^GATC,MboI; A^AGCTT,HindIII. This field is required if Digested Genome File is left empty.

- Genome assembly *(STRING: OPTIONAL/REQUIRED)* :   The genome assembly build version of the reference genome that is used to map the pairs. It should be in the format ’buildVersion,source’. Eg. hg19,UCSC. This field is required if Digested Genome File is left empty.

- Fasta File *(STRING: OPTIONAL/REQUIRED)* :   The path to the fasta file containing the genomic sequence. This field is required if Digested Genome File is left empty.

- Transcript List File *(STRING: OPTIONAL/REQUIRED)* :   The path to the file containing the list of annotated transcripts in the genome. It should be same file used to design probes. It should also be sorted by gene name. Either Transcript List file or SNV List file is required. Both can be used together. The file must be in the BED detail 6+2 file format as described in the [File Formats](#file-formats) section.

- SNV List File *(STRING: OPTIONAL/REQUIRED)* :   The path to the file containing the list of extra regions (such as SNVs or known enhancers) used. Either Transcript List file or SNV List file is required. Both files can be used together. The file must be in the BED detail 6+2 file format as described in the [File Formats](#file-formats) section.

- Negative control region File *(STRING: OPTIONAL/REQUIRED)* :   The path to the Negative Control Region File in BED format from HiCapTools `ProbeDesigner`. This field is required if Calculate p_values is ‘Yes’ in configFile.txt.

- Target tags *(STRING: REQUIRED)* :  The target of each probe should be defined explicitly using the target tags. Probes can target promoters, SNVs or negative control or other regions. The values in the ‘target’ tag in the Attributes field with which Probes are annotated in the Probe gff3 files are shown below. If more than one target term is associated with a probe, put them on the same line separated by commas. The below values do not have to be changed if the probes used were designed using HiCapTools `ProbeDesigner`.

    -   Promoters=promoter

    -   SNVs=SNV

    -   Negative controls=neg_ctrl

    -   Other=other

- Number of Experiments *(INTEGER: REQUIRED)* :   The number of experiments (BAM or pairs files) from which proximities must be called.

- Experiment details fields :   The three experiment details fields must be copied, pasted and populated with values as many times as the Number of Experiments.

    - Experiment BAM File Name Path *(STRING: REQUIRED)* :   The path to the reads from the HiCap experiment: a coordinate-sorted, indexed BAM file, or a pairtools `.pairs` / `.pairs.gz` file (chosen from the file name). With pairs input, read positions come from the 5' ends in the pairs file, and rescued pairs (UR/RU) are counted at the positions pairtools chose, so counts can differ slightly from the same data given as BAM.

    - Experiment Name *(STRING: REQUIRED)*  :   The name of the experiment.

    - Probe Design Name *(STRING: REQUIRED)* :   The value of the tag ‘design’ in the Attributes field in the Probe file used in the experiment. This is the name of the probe design and can be relevant when multiple probe designs are contained within one probe file.

### Pooled calling

Pooled calling is an additional probe-distal caller in `ProximityDetector`. It is made for two common situations: replicates that are each too shallow to call interactions on their own, and samples with no replicates at all (for example clinical samples). It calls interactions per *condition*, which is either a group of experiments pooled together or a single experiment, and it takes its p values directly from the negative-control (NC) probes, so they stay calibrated without distributional assumptions. Switch it on with `Pooled Calling = Yes` and `Calculate p_values = Yes`; the standard outputs are still written.

#### How it works

1. **Units.** The promoter end is the padded probe window, as in standard calling. At the other end, restriction fragments are grouped into units of `Unit Size` consecutive fragments (default 4), counted from the chromosome start, as in the CHiCAGO 4-fragment map. Each promoter × unit pair with reads is a test. The unit containing the probe, units closer than `Minimum Junction Distance` or further than `Max Pooled Distance`, and blacklisted units are skipped.
2. **Per-sample score.** For each experiment, a background is built from the non-zero unit counts of all promoter probes per distance bin, using the same bin size, variance formula and smoothing window as the standard probe-distal background. Each test gets z = (count − mean) / SD.
3. **Combining samples.** The z values of the experiments in a condition are combined with Stouffer's method, S = Σz / √n. For a single-sample condition S is simply z.
4. **Which rows are tested.** A promoter × unit is tested in a condition only if its read pairs (summed over the condition's experiments) reach that condition's threshold: `Min Pairs Single`, `Min Pairs Pooled`, or the number on its `Condition` line.
5. **Empirical p value.** The NC probes are scored in exactly the same way and filtered with the same threshold, so tests and null always share one filter. p_empirical = (NC tests at that distance with score ≥ S, + 1) / (NC tests at that distance, + 1), pooled over the smoothing window. Only the number of samples or conditions needs to be corrected for.
6. **Calls.** A tested row is called in a condition when p_empirical ≤ `Pooled p threshold` (default 0.01). p values are written for every tested row, so stricter cut-offs can be applied afterwards.

#### Example

Two cell stages with two replicates each, called both pooled per stage and per single replicate. Complete example files for this set-up are in `bin/config/`: [`configFile_pooled_example.txt`](bin/config/configFile_pooled_example.txt) and [`ExperimentFile_pooled_example.txt`](bin/config/ExperimentFile_pooled_example.txt). Copy them and fill in your own paths and experiment names. The pooled settings in the config are:

```
Calculate p_values=Yes
Pooled Calling=Yes
Unit Size=4
Min Pairs Single=4
Min Pairs Pooled=5
Pooled p threshold=0.01
Pooled Null=Distance
Condition=iPSC:iPSC.rep1,iPSC.rep2
Condition=NSC:NSC.rep1,NSC.rep2
Condition=iPSC.rep1:iPSC.rep1
Condition=iPSC.rep2:iPSC.rep2
Condition=NSC.rep1:NSC.rep1
Condition=NSC.rep2:NSC.rep2
```

The names after the colon must match the Experiment Name fields in the experiment file. Then run all chromosomes at once from the `bin` folder (paths in the config files, such as `config/ExperimentFile_pooled_example.txt`, are relative to the folder HiCapTools is run from):

```bash
cd bin
./HiCapTools ProximityDetector -m PrintProximities -p NonNeg -c chrAll -config config/configFile_pooled_example.txt
```

#### Running per chromosome on a cluster

For large data sets, run one job per chromosome, each with all samples (so every contact seen in any sample is reported for all samples):

```bash
./HiCapTools ProximityDetector -m PrintProximities -p NonNeg -c chr1 -config config/configFile_pooled_example.txt
```

Each per-chromosome job builds its background from the promoters of that chromosome only, so its Pooled files are provisional. When all jobs have finished, merge them:

```bash
python3 ../scripts/merge_pooled.py -config config/configFile_pooled_example.txt -o <output prefix> <folder with the per-chromosome outputs>
```

This re-scores every chromosome against the genome-wide background (giving the same result as a `-c chrAll` run) and also concatenates the standard Probe_Distal, Probe_Probe and AllInteractions files into genome-wide files, in digest-file order. Add `--pooled-only` to skip the standard files. The script needs Python 3 with numpy and pandas.

The read-pair thresholds are read again from the config given to `merge_pooled.py`. A useful pattern is to run the chromosome jobs with low thresholds (e.g. `Min Pairs Single=2`, `Min Pairs Pooled=2`) and set the final thresholds only in the config passed to the merge. Different thresholds can then be compared without re-running the chromosome jobs.

#### Choosing the read-pair thresholds

- **Single samples:** `Min Pairs Single=4` (default).
- **Two replicates:** `Min Pairs Pooled=5`. On the FANTOM6 HiCap data, 5 gave 22 % more fine-mapped eQTL–gene contacts than 6 at the same eQTL selectivity, with calibrated p values. The default is 6, the safer choice when the number of replicates per condition varies.
- **More replicates:** the threshold is a sum and is not scaled by the number of samples, so raise it for larger conditions, e.g. `Condition=name:exp1,exp2,exp3,exp4:8`.

#### Reading the results

Use the Summary file to judge a threshold. For each condition, distance band (all, 10–50 kb, 50–250 kb, 250 kb–2 Mb) and p value (0.05 to 0.0001), it gives the number of tests and calls for promoters and NC probes, and an NC-based estimated FDR, (NC calls / NC tests) × promoter tests / promoter calls. On the FANTOM6 data at p ≤ 0.01, the estimated FDR was about 5–7 % overall, and up to about 10 % at 250 kb–2 Mb for single samples. At p ≤ 0.001 it was about 1 % or lower in every band.

To check a run independently, set `HICAPTOOLS_POOLED_DUMP=<file>` to write every test (NC included) and compare it with `test/verify_pooled.py`, a separate re-implementation in Python.

### File Formats

#### Input Files

##### Transcript Files

* Transcript List File for Feature probes

The transcript list file must be in the BED detail 6+2 format. The file must have a single track line. The fourth column must contain the gene name and the seventh column must contain the transcript name (which will be reported in the output file). An example is shown below. The file MUST be sorted by gene name. The sortTranscriptFile.sh script available in the scripts directory can be used to sort the file (sh sortTranscriptFile.sh /path/to/unsortedfile).

```
track name=ExampleTranscriptList type=bedDetail description="Example TranscriptList track"
chr1    34553   36081   FAM138A .       -       ENST00000417324.1       FAM138A
chr1    69090   70008   OR4F5   .       +       NM_001005484    OR4F5
chr1    367658  368597  OR4F16  .       +       NM_001005277    OR4F16
```

* Transcript File for Negative control probes

The transcript file for negative controls can be constructed from the UCSC Table browser by choosing the ’Genes and Gene Predictions’ from group, and relevant option from table and getting the output. 
The file MUST then be SORTED by gene name and the fields separated by tabs. A sorted file can be produced using the sortNegativeControlTranscriptFile.sh script (sh sortNegativeControlTranscriptFile.sh /path/to/unsortedfile) available in the scripts directory. The headers are as from the UCSC refGene table. 
    
```
#bin  name  chrom strand  txStart txEnd cdsStart  cdsEnd  exonCount exonStarts  exonEnds  score name2 cdsStartStat  cdsEndStat  exonFrames
1034  NM_130786 chr19 - 58858171  58864865  58858387  58864803  8 58858171,58858718,58861735,58862756,58863648,58864293,58864657,58864769,  58858395,58859006,58862017,58863053,58863921,58864563,58864693,58864865,  0 A1BG  cmpl  cmpl  1,1,1,1,1,1,1,0,  
1034  NR_015380 chr19 + 58863335  58866549  58866549  58866549  4 58863335,58864744,58865079,58865734,  58864410,58864840,58865223,58866549,  0 A1BG-AS1  unk unk -1,-1,-1,-1,

```            

##### SNV Files

The SNV files must be in the BED detail 6+2 format. The file must have a single track line as shown in the example below. The description field (eigth column) will be reported in the output file.

```
track name=SNVTrack type=bedDetail description="Example SNV track"
chr4  135522740	135522740	rs10026364	 .  + PMID:21347282OA	Coronary_heart_disease_gwas
chr10	104594507	104594507	rs1004467	. + PMID:19430479	Systolic_blood_pressure_gwas

```

##### Forbidden regulatory regions File

This file must be in the standard BED format with minimum three fields.

##### Probe File

The Probe files outputted by the `ProbeDesigner` and required as input by the `ProximityDetector` are in the gff3 format with some custom tags in the Attributes field. The custom tags are

 *   _side_ can be ‘L’ or ‘R’ depending on whether the probe is
        designed upstream or downstream of target position/fragment.

 *   _target_ can be ‘promoter’, ‘SNV’ or ‘neg_ctrl’ if probes are
        designed by HiCapTools `ProbeDesigner`.

 *   _design_ the base file name provided in ProbeConfig.txt

 *   _featuresinvicinity_ the other features in the vicinity of this
        probe other than primary target as calculated from Cluster
        Promoters option. This is a comma separated list.

 *   _targettss_ the TSS which the probe targets for a Feature Probe
        (not applicable for negative control probes)

 * _distancetotss_ the distance to the TSS the probe targets for a
        Feature Probe (not applicable for negative control probes)

    Example:
```
 ##gff-version 3.2.1 
 ##genome-build UCSC hg19 
 chr1 . probe 112298382 112298502 . . . Name=DDX20; transcriptid=NM_007204; side=R; target=promoter; design=T1; featuresinvicinity=none; targettss=112298189; distancetotss=313
 ```

##### Negative control region File

The Negative control region File outputted by the `ProbeDesigner`, and required as input by the `ProximityDetector` if P-values are to be calculated, are in the BED format with the additional optional field ‘name’.


##### Experiment File

This file is required as input for the `ProximityDetector`. It should be a coordinate-sorted, indexed BAM file or a pairtools `.pairs` / `.pairs.gz` file.


#### Output Files

##### I. ProbeDesigner
* ProbeDesignLog File : This file contains the message log from a ProbeDesigner run.

* Probe file : This file contains the probe information in the gff3 file format and is required as input to ProximityDetector. It is named in the format "BaseFileName.assemblyVer_chrN.RestrictionEnzyme.date.gff3".

* Probe Sequence File : This file contains the sequence information of the probes and is named in the format "BaseFileName.assemblyVer.ProbeSequences.RestrictionEnzyme.date.txt". This file can be readily submitted to Agilent Technologies custom probe design tool.

* Probe Design Summary file : This file contains the summary information of number of probes designed against features. It is named in the format "BaseFileName.assemblyVer.ProbeDesignSummary_chrN.RestrictionEnzyme.date.txt". 

* Negative control Probe file : This file in the the gff3 format contains negative control probe information and is required as input to ProximityDetector. It is generated only when the "Design negative probe set option" is set to Yes.

* Negative control Probe region File :This file in the BED format contains the list of restriction enzyme fragments for which negative control probes have been designed.  It is generated only when the "Design negative probe set option" is set to Yes.

* Negative control Probe sequence file : This file in the TXT format contains the sequence information of the negative control probes. It is generated only when the "Design negative probe set option" is set to Yes. This file can be readily submitted to Agilent Technologies custom probe design tool.
    
`
##### II. ProximityDetector

* ProxDetectLog File : This file contains the message log from a ProximityDetector run.

* Background Levels files : These files contains the values of mean and standard deviation for background levels of 'Probe-Distal' and 'Probe-Probe' proximities calculated from the proximities of the negative control probe set. A file each for 'Probe-Distal' and 'Probe-Probe' background levels will be generated for each input experiment file.

* Probe_Distal Proximities files : The files contain information about the proximities with distal interacting regions gainst the Probe sets called from the input experiment files. They are named in the format 'BaseFileName.AssemblyVer.chrN.Proximities.Probe_Distal.date.txt'. The file with proximities from the negative control probe set will be indicated with a 'NegCtrl' in the file name. The following information is reported for each proximity
    1. Probe : Target feature, location in chromosome, type of probe
    2. Distal region : location in chromosome
    3. Proximity : Distance between interacting fragments, and Supporting pairs, p-value and strand combination\* from each input experiment file.
* Probe_Probe Proximities files : The files contain information about the proximities with Probe regions against the Probe sets called from the input experiment files. These files are named in the format 'BaseFileName.AssemblyVer.chrN.Proximities.Probe_Probe.date.txt'. The file with proximities from the negative control probe set will be indicated with a 'NegCtrl' in the file name. The following information is reported for each proximity
    1. Probe region 1: Target feature, location in chromosome, type of probe
    2. Probe region 2: Target feature, location in chromosome, type of probe
    3. Proximity : Distance between interacting fragments, and Supporting pairs, p-value and strand combination\* from each input experiment file.
* Pooled calling files (when `Pooled Calling = Yes`; see [Pooled calling](#pooled-calling)) :
    1. `BaseFileName.AssemblyVer.chrN.Proximities.Probe_Distal.Pooled.date.txt` : every tested promoter × unit row, with the read pairs of each experiment and, per condition, `<condition>_SumPairs`, `_Score`, `_p_empirical` (plus `_p_global` with `Pooled Null = Both`) and `_Call` (1 = called).
    2. `BaseFileName.AssemblyVer.chrN.AllInteractions.Pooled.date.txt` : the same columns, only rows called in at least one condition. This is the usual file to start from.
    3. `...Proximities.Probe_Distal.Pooled.Summary.date.txt` : tests, calls, NC calls and NC-based estimated FDR per condition, distance band and p value threshold.
    4. `...Pooled.BackgroundSums.date.txt` and `...Pooled.NC.date.txt` : background and negative-control tables used by `scripts/merge_pooled.py` to merge per-chromosome runs.

    After `merge_pooled.py`, the genome-wide files are named `<output prefix>.Proximities.Probe_Distal.Pooled.txt`, `<output prefix>.AllInteractions.Pooled.txt` and `<output prefix>.Proximities.Probe_Distal.Pooled.Summary.txt`. Use these, not the per-chromosome Pooled files.
* EmpiricalNC files (when `PValueMethod = EmpiricalNC`) : `<experiment>.<assembly>.Probe_Distal.EmpiricalNC.date.txt` reports the pooled negative-control count distribution per distance bin.
* AllInteractions files : When `Generate Integrated Interactions = Yes`, these files combine probe-distal and probe-probe rows in one table. Distal interacting intervals separated by at most 150 bases receive the same `MergedInteractorID`; the interactions are not collapsed, so every original row and its supporting-pair and p-value columns remain present. A separate `AllInteractions.NegCtrls` file is produced when negative-control proximity outputs are requested.
   
   \* The strand combination (or orientation) gives the read orientations of the read pairs, that is, if the reads are on the forward or reverse strands. This means that there will be four possible combinations - forward-forward, forward-reverse, reverse-forward and reverse-reverse depending on the orientation of the first and second read pairs respectively. The ProximityDetector output files report the strand combination in the format a_b_c_d, where a gives the number of forward-forward read pair combinations,  b gives the number of forward-reverse, c the reverse-forward and d the reverse-reverse. The sum of a, b, c and d is equal to the total number of supporting pairs, which is also reported separately. The strand combination information may reveal information on how constrained the chromosome conformation is at that location.
        
##### III. Common

* Restriction Enzyme Digest File : This file will be generated if the 'Digested Genome File' field is left blank in ProbeDesigner/ProximityDetector.

### References and Acknowledgements

-  [bioio](https://github.com/dancooke/bioio) (Daniel Cooke)   
-  [HiCUP](https://www.bioinformatics.babraham.ac.uk/projects/hicup/)(Babraham Bioinformatics)
