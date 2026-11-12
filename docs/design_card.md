# Design card: fusegraph (assembly)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| metamdbg | 0.373 | 0.479 |
| metaflye | 0.247 | 0.292 |
| metaspades | 0.452 | 0.438 |
| myloasm | 0.402 | 0.625 |
| megahit | 0.556 | 0.500 |

myloasm explains the largest share of this tool's components alone (0.625).

## Outside the library

RUS is 0.250: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 1 unmapped item as explained gives RUS 0.200; counting it as unexplained gives 0.400.

The reference tools score 0.125 to 0.533 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: metamdbg 0.528, metaflye 0.429, metaspades 0.533, myloasm 0.398, megahit 0.125. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.250, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| graph_model | `graph_model/de_bruijn_graph/single_k_de_bruijn/unlisted` | published_in_field | Velvet (Zerbino and Birney 2008) builds its graph for one k-mer length, and Ray Meta (Boisvert et al. 2012) is run with one k-mer size (31 in the benchmark of Nurk et al. 2017). | assembler.cpp:57-57; assembler.cpp:64-64; assembler.cpp:78-78; assembler.cpp:80-80; assembler.cpp:188-188; driver.py:68-68; driver.py:71-71; driver.py:73-73 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| consensus_and_polishing | ONT path bases are expanded using rounded, clamped mean central homopolymer run lengths accumulated per k-mer; the admitted observation initializes the run sum and count, and linear paths omit the outer compressed half-k symbols. | No family/method fits the specific run-length reconstruction: it does not reconstruct a minimizer-chain path from mapped reads, align reads into a pileup or partial-order graph, evaluate bubble likelihoods, or use a learned model. The broad compression-and-restoration choice is already mapped under read_error_handling. |

Slots in which the mapping found no component: sequence_overlap_detection, coverage_model, strain_and_variant_handling, consensus_and_polishing, scaffolding.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 152 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 cc7de9fb3df4.
- Reference library: assembly_sota_v1 (metamdbg, metaflye, metaspades, myloasm, megahit).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
