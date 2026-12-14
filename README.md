# Methicillin-resistant Staphylococcus saprophyticus aboard the International Space Station reveals a rare dual-resistance genotype
Enos G. Jadlin1,†, Nitin K. Singh2, 3,†, Nidia S. Trovao4, 5, 6*, Aneta Gaine Kovářová7, Darren Martin8, Pratyay Sengupta9, 10, Stefan J. Green11, Karthik Raman1, 10, 12, Georgios Miliotis7, and Kasthuri Venkateswaran2, 13* 

1 Department of Biotechnology, Bhupat and Jyoti Mehta School of Biosciences, Indian Institute of Technology Madras, Chennai, Tamil Nadu, 600036, India

2 Jet Propulsion Laboratory, California Institute of Technology, M/S 89-2, 4800 Oak Grove Dr., Pasadena, CA 91109, USA

3 Department of Industrial Relations, Division of Occupational Safety and Health, Oakland, CA 94611, USA

4 Department of Pathobiology, College of Veterinary Medicine, University of Illinois Urbana-Champaign, Urbana, IL 61802, USA

5 Carl R. Woese Institute for Genomic Biology, University of Illinois Urbana-Champaign, Urbana, IL 61802, USA

6 National Center for Supercomputing Applications, University of Illinois Urbana-Champaign, Urbana, IL 61802, USA

7 Antimicrobial Resistance and Microbial Ecology Group, School of Medicine, University of Galway, Galway, H91 TK33, Ireland

8 Department of Integrative Biomedical Sciences, Computational Biology Group, Institute of Infectious Disease and Molecular Medicine, University of Cape Town, Anzio Road Observatory, Cape Town 7549, South Africa

9 Department of Energy Joint Genome Institute, Lawrence Berkeley National Laboratory, Berkeley, CA 94720, USA 

10 Center for Integrative Biology and Systems Medicine (IBSE), Indian Institute of Technology Madras, Chennai, Tamil Nadu, 600036, India

11 Genomics and Microbiome Core Facility, Rush University, Chicago, IL, USA

12 Wadhwani School of Data Science and AI, Indian Institute of Technology Madras, Chennai, Tamil Nadu, 600036, India

13 Department of Space Studies, University of North Dakota, Grand Forks, ND 58202, USA

† These authors contributed equally to this work and shared first authorship. They are listed alphabetically by surname.

\* Corresponding authors.
### Background:
The International Space Station (ISS) represents a uniquely isolated, closed built environment shaped by microgravity, elevated carbon dioxide levels, altered fluid dynamics, and chronic low-dose ionizing radiation. Within this confined habitat, human-associated bacteria persist on surfaces and astronauts, raising important questions about microbial adaptation, horizontal gene transfer, and antimicrobial resistance (AMR). One opportunistic pathogen of growing clinical relevance is *Staphylococcus saprophyticus*, a coagulase-negative staphylococcal commensal of human skin and mucosal surfaces and a leading cause of uncomplicated urinary tract infections. During spaceflight microbial surveillance aboard the ISS, we identified *S. saprophyticus* isolate `F11_3S_D3_EB2` (`GCA_053621635.1`), which exhibits dual resistance to both β-lactam antibiotics (oxacillin and cefoxitin) and topical mupirocin (`MIC > 256 µg/mL`), a frontline decolonization agent used to prevent staphylococcal infections.

Detailed scripts and procedures are given on the [Wiki](https://github.com/nidiatrovao/Staphylococcus_saprophyticus/wiki) page.

Our analysis is distributed into four major parts:
1. Global comparative genomics and large-scale resistome/metal-tolerance screening across 584 quality-filtered *Staphylococcus saprophyticus* genomes (83 ISS and 501 terrestrial isolates)
2. Replicon localization (`MOB-suite`) and multi-method `mecA` flanking mobilome extraction (`Prokka` + `ISfinder` `BLASTn` coordinate deduplication) to resolve Class A SCC*mec* and `ccrA5B5` cassette architecture
3. Closed hybrid genome reconstruction (`F11_3S_D3_EB2`) and comparative plasmid analysis of the `18,267-bp` `AA098` `mupA`-carrying plasmid against terrestrial clinical counterparts (`1610592`)
4. Time-calibrated phylodynamic reconstruction (`IQ-TREE` and `TreeTime`) across the dated global phylogeny ($n = 493$) to trace Earth-to-ISS introduction events and evolutionary convergence

Here we have the overview of our workflow:

![Workflow Overview](assets/workflow_overview.png)

### Results:
By integrating closed hybrid assembly with population-scale comparative genomics across 584 quality-controlled *S. saprophyticus* genomes, we resolved the exact structural basis of dual methicillin and high-level mupirocin resistance in spaceflight isolate `F11_3S_D3_EB2`. Replicon-level partitioning revealed that these two resistance phenotypes are compartmentalized onto distinct genetic elements: methicillin resistance is encoded chromosomally within an intact Class A *mec* operon (`mecI–mecR1–mecA`) associated with a `ccrA5B5` recombinase complex and flanked by `IS431`/`IS257` insertion sequences, whereas high-level mupirocin resistance (`mupA`) is carried independently on a closed `18,267-bp` extrachromosomal plasmid (`AA098`). Comparative plasmid alignment demonstrated extensive sequence and structural conservation between the ISS `AA098` plasmid and a `20,477-bp` `mupA`-harboring plasmid contig (`JARZKI010000014.1`) from terrestrial clinical strain `1610592`, pointing to convergent acquisition of mobile mupirocin resistance across distinct lineages. Furthermore, time-calibrated phylodynamic inference demonstrated that ISS *S. saprophyticus* populations stem from multiple independent Earth-to-ISS introduction events rather than single-clone persistence, with no evidence of ISS-to-Earth back-transfer.

### Conclusions:
Our comprehensive genomic, mobilome, and phylodynamic investigation illuminates how modular, replicon-partitioned resistance architectures enable *Staphylococcus saprophyticus* to combine chromosomal β-lactam resistance with plasmid-borne decolonization resistance. The implications of these findings are two-fold. First, they establish a high-resolution, replicon-aware framework for characterizing chimeric SCC*mec* elements and extrachromosomal resistance plasmids in coagulase-negative staphylococci without relying on *S. aureus*-centric typing assumptions. Second, they underscore the importance of routine genomic and phenotypic surveillance—including topical decolonization agents such as mupirocin—to safeguard astronaut health and prevent the establishment of multidrug-resistant opportunistic pathogens in closed spaceflight habitats.
[![CC BY 4.0][cc-by-shield]][cc-by]

[cc-by]: http://creativecommons.org/licenses/by/4.0/
[cc-by-shield]: https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg
