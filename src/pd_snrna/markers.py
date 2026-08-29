from __future__ import annotations


CELL_TYPE_MARKERS: dict[str, list[str]] = {
    "Neuron": ["RBFOX3", "SNAP25", "SYT1"],
    "Dopaminergic neuron": ["TH", "SLC6A3", "SLC18A2", "NR4A2"],
    "Astrocyte": ["GFAP", "AQP4", "SLC1A3", "ALDH1L1"],
    "Microglia": ["P2RY12", "CX3CR1", "C1QA", "C1QB"],
    "Oligodendrocyte": ["MBP", "MOG", "PLP1", "OLIG1"],
    "OPC": ["PDGFRA", "CSPG4", "VCAN"],
    "Endothelial": ["CLDN5", "FLT1", "PECAM1"],
    "Pericyte": ["PDGFRB", "RGS5", "CSPG4"],
}

