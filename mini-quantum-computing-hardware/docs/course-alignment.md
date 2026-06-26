# Course Alignment — mini-quantum-computing-hardware

## MIT 8.511 — Superconducting Qubits (Devoret/Schoelkopf)
| Topic | Covers? | Implementation |
|-------|---------|---------------|
| Circuit QED Hamiltonian | ✅ | `CircuitQEDParams` |
| Transmon qubit | ✅ | `transmon_init()` |
| Dispersive readout | ✅ | `cqed_readout_signal()` |
| Josephson junction | ✅ | `josephson.c` full physics |
| Qubit control & DRAG | ✅ | `drag_create()` |

## Stanford PHYSICS 450 — Adv QM
| Topic | Covers? | Implementation |
|-------|---------|---------------|
| Density matrices | ✅ | `DensityMatrix1Q` |
| Lindblad equation | ✅ | `lindblad_evolve()` |
| Quantum measurement | ✅ | State tomography |

## Berkeley PHYS 242 — Condensed Matter
| Topic | Covers? | Implementation |
|-------|---------|---------------|
| Superconductivity | ✅ | Josephson physics |
| Topological order | ✅ | Surface code |
| Quantum phase transitions | Partial | MQT crossover |

## Caltech Ph 230 — QFT
| Topic | Covers? | Implementation |
|-------|---------|---------------|
| Circuit quantization | ✅ | `SuperconductingQubit` |
| Effective field theory | Documented | — |

## Princeton PHY 525 — QM
| Topic | Covers? | Implementation |
|-------|---------|---------------|
| Quantum information | ✅ | Gates, tomography, RB |
| Error correction | ✅ | Surface code, stabilizers |

## Cambridge Part III — QFT/GR/CM
| Topic | Covers? | Implementation |
|-------|---------|---------------|
| Advanced QFT methods | Documented | Bosonic code API |
| Condensed matter theory | ✅ | Squid, JJ, MQT |

## Oxford CMT/QFT
| Topic | Covers? | Implementation |
|-------|---------|---------------|
| Topological phases | ✅ | Surface code geometry |
| Quantum matter | ✅ | Superconducting qubits |

## ETH 402-0800 — CM
| Topic | Covers? | Implementation |
|-------|---------|---------------|
| Superconductivity | ✅ | Josephson, SQUID |
| Mesoscopic physics | ✅ | CPB, charge dispersion |

## Tokyo University
| Topic | Covers? | Implementation |
|-------|---------|---------------|
| Quantum optics | ✅ | Circuit QED |
| Solid state quantum info | ✅ | Transmon physics |
