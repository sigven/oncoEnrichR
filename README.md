# oncoEnrichR <a href="https://sigven.github.io/oncoEnrichR/"><img src="man/figures/logo.png" align="right" height="130" width="113"/></a>

**oncoEnrichR** is an R package for functional interrogation of human gene lists
in the context of cancer. The package leverages an extensive amount of prior 
molecular knowledge that allows for biological interpretation along 
multiple dimensions, both at the systems level and at the level of individual genes.

Web-based access to **oncoEnrichR** (through the [Galaxy platform](https://usegalaxy.org/)) is available at 
[**https://oncotools.elixir.no**](https://oncotools.elixir.no/tool_runner?tool_id=toolshed.g2.bx.psu.edu%2Frepos%2Fsigven%2Foncoenrichr%2Foncoenrichr_wrapper%2F1.6.3). 

__NOTE__: _Web-based access to oncoEnrichR is unfortunately not operating with the latest release due to Galaxy/Docker issues. Please use the R package for the latest version of the tool._


**oncoEnrichR** is primarily intended for exploratory analysis and prioritization 
of a gene list (referred to here as **query set**) from high-throughput cancer 
biology experiments, e.g. CRISPR screens, protein proximity labeling, or gene 
expression profiling. In principle, oncoEnrichR can be relevant for any screen 
or analysis that produces a list of human gene _hits_ that needs functional
annotation and/or prioritization with respect to cancer relevance. The tool 
queries a number of high-quality data resources in order to assemble 
cancer-relevant annotations and analyses in an interactive report.

<br>

<img src="man/figures/oncoenrichr_overview.png" align="center" border="0"/>

## Getting started

-   [What types of questions can be answered by oncoEnrichR?](https://sigven.github.io/oncoEnrichR/index.html#questions-addressed-by-oncoenrichr)
-   [Output views from oncoEnrichR](https://sigven.github.io/oncoEnrichR/articles/output.html)
-   [Installation instructions](https://sigven.github.io/oncoEnrichR/articles/installation.html)
-   [Running instructions](https://sigven.github.io/oncoEnrichR/articles/running.html)
-   [Annotation resources available in oncoEnrichR](https://sigven.github.io/oncoEnrichR/articles/annotation_resources.html)

## News

-   December 21th 2026: [**1.6.3 release**](https://sigven.github.io/oncoEnrichR/articles/CHANGELOG.html#version-1-6-3)
-   August 6th 2026: [**1.6.2 release**](https://sigven.github.io/oncoEnrichR/articles/CHANGELOG.html#version-1-6-2)
-   December 16th 2025: [**1.6.1 release**](https://sigven.github.io/oncoEnrichR/articles/CHANGELOG.html#version-1-6-1)
-   September 19th 2025: [**1.6.0 release**](https://sigven.github.io/oncoEnrichR/articles/CHANGELOG.html#version-1-6-0)
-   February 27th 2025: [**1.5.3 release**](https://sigven.github.io/oncoEnrichR/articles/CHANGELOG.html#version-1-5-3)
-   September 9th 2024: [**1.5.2 release**](https://sigven.github.io/oncoEnrichR/articles/CHANGELOG.html#version-1-5-2)

## Example report

<a href="https://doi.org/10.5281/zenodo.4022173"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.4022173.svg" alt="DOI"></a>

## Citation

If you use oncoEnrichR, please cite the following publication:

Sigve Nakken, Sveinung Gundersen, Fabian L. M. Bernal, Dimitris Polychronopoulos, Eivind Hovig, and Jørgen Wesche. **Comprehensive interrogation of gene lists from genome-scale cancer screens with oncoEnrichR** (2023). Int J Cancer. [doi:10.1002/ijc.34666](https://doi.org/10.1002/ijc.34666)

### Contact

sigven AT ifi.uio.no

### Funding and Collaboration

oncoEnrichR is supported by the [Centre for Cancer Cell Reprogramming](https://www.med.uio.no/cancell/english/) at the [University of Oslo](https://www.uio.no)/[Oslo University Hospital](https://radium.no), and [Elixir Norway (Oslo node)](https://elixir.no/organization/organisation/elixir-uio).

<br> <br>

<p float="left">
  <a href="https://www.med.uio.no/cancell/english/">
     <img src="man/figures/can-cell.png" width="150" >
  </a>
  &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;
  <a href="https://elixir.no/organization/organisation/elixir-uio">
     <img src="man/figures/elixir_norway.png" width="200" />
  </a>
</p>
