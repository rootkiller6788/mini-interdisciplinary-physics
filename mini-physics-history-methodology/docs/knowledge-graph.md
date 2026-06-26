# Knowledge Graph — mini-physics-history-methodology

## L1 Definitions (Complete ✅)
| Entry | Type | Location |
|-------|------|----------|
| physicist_t | struct | include/physics_history.h |
| discovery_t | struct | include/physics_history.h |
| paradigm_t | struct | include/physics_history.h |
| research_program_t | struct | include/physics_history.h |
| physics_epoch_t | enum (6 epochs) | include/physics_history.h |
| physics_branch_t | enum (16 branches) | include/physics_history.h |
| hypothesis_t | struct | include/scientific_methodology.h |
| experiment_t | struct | include/scientific_methodology.h |
| theory_t | struct | include/scientific_methodology.h |
| evidence_t | struct | include/scientific_methodology.h |
| bayesian_model_t | struct | include/bayesian_confirmation.h |
| bayes_factor_result_t | struct | include/bayesian_confirmation.h |
| conjugate_prior_t | struct | include/bayesian_confirmation.h |
| paper_t | struct | include/scientometrics.h |
| author_t | struct | include/scientometrics.h |
| citation_network_t | struct | include/scientometrics.h |
| coauthorship_network_t | struct | include/scientometrics.h |
| fermi_node_t | struct | include/fermi_estimation.h |
| fermi_problem_t | struct | include/fermi_estimation.h |
| fermi_result_t | struct | include/fermi_estimation.h |
| dimensional_vector_t | struct | include/fermi_estimation.h |
| buckingham_pi_result_t | struct | include/fermi_estimation.h |
| paradigm_competition_t | struct | include/paradigm_model.h |
| anomaly_t | struct | include/paradigm_model.h |

## L2 Core Concepts (Complete ✅)
| Concept | Implementation |
|---------|----------------|
| Kuhn's Paradigm Theory | paradigm_model.c (lifecycle, crisis, incommensurability) |
| Popper's Falsificationism | scientific_methodology.c (falsifiability test, demarcation) |
| Lakatos' Research Programmes | physics_history.c (hard core, protective belt, assess) |
| Bayesian Confirmation Theory | bayesian_confirmation.c (confirmation measure, Carnap) |
| Inductive Reasoning | scientific_methodology.c (inductive_inference) |
| Deductive-Nomological Model | scientific_methodology.c (deductive_prediction) |
| Abductive Reasoning (Peirce) | scientific_methodology.c (abductive_inference) |
| Duhem-Quine Thesis | scientific_methodology.c (holistic test) |
| Planck Principle | paradigm_model.c (generational acceptance) |
| Feyerabend's Epistemological Anarchism | paradigm_model.c (anarchism index) |
| Fermi Estimation Methodology | fermi_estimation.c (decomposition, propagation) |
| Dimensional Analysis | fermi_estimation.c (homogeneity, pi theorem) |
| Science of Science (Scientometrics) | scientometrics.c (h-index, impact, networks) |

## L3 Mathematical Structures (Complete ✅)
| Structure | Implementation |
|-----------|----------------|
| Bayes' Theorem | bayesian_confirmation.c (core, log-space) |
| Bayes Factor (Jeffreys) | bayesian_confirmation.c (BF, interpretation scale) |
| Conjugate Priors | bayesian_confirmation.c (Beta-Binomial, Normal-Normal) |
| BIC Approximation | bayesian_confirmation.c (Schwarz criterion) |
| AIC + Akaike Weights | bayesian_confirmation.c |
| Dimensional Vectors | fermi_estimation.c (vector algebra) |
| Dimension Matrix Rank | fermi_estimation.c (Gaussian elimination) |
| Buckingham Pi Theorem | fermi_estimation.c |
| Logistic Diffusion Model | paradigm_model.c (adoption dynamics) |
| Shannon Entropy | bayesian_confirmation.c |
| PageRank for Papers | scientometrics.c |
| Lotka/Bradford/Zipf Laws | scientometrics.c |

## L4 Fundamental Laws (Complete ✅)
| Law | Implementation |
|-----|----------------|
| Bayes Theorem | bayesian_confirmation.c |
| Buckingham Pi Theorem | fermi_estimation.c (main algorithm) |
| Popper's Falsifiability Criterion | scientific_methodology.c |
| Occam's Razor | scientific_methodology.c |
| Dimensional Homogeneity (Fourier) | fermi_estimation.c |
| Lotka's Law of Scientific Productivity | scientometrics.c |
| Bradford's Law of Scattering | scientometrics.c |
| Zipf's Law | scientometrics.c |
| Price's Law of Exponential Growth | scientometrics.c |
| Planck's Principle | paradigm_model.c |
| Kuhn's Incommensurability | paradigm_model.c + physics_history.c |

## L5 Computational Methods (Complete ✅)
| Algorithm | Location |
|-----------|----------|
| h-index Computation | scientometrics.c |
| g-index Computation | scientometrics.c |
| PageRank for Citation Networks | scientometrics.c |
| Girvan-Newman Community Detection | scientometrics.c |
| Bayes Factor Computation | bayesian_confirmation.c |
| BIC Model Comparison | bayesian_confirmation.c |
| Laplace Approximation | bayesian_confirmation.c |
| Bayesian MAP Estimation | bayesian_confirmation.c |
| Bayesian Sequential Update | bayesian_confirmation.c |
| Conjugate Prior Update | bayesian_confirmation.c |
| Paradigm Lifecycle Simulation | paradigm_model.c |
| Anomaly Accumulation Dynamics | paradigm_model.c |
| Fermi Monte Carlo Estimation | fermi_estimation.c |
| Factor Propagation | fermi_estimation.c |
| Rayleigh Dimensional Analysis | fermi_estimation.c |
| Clustering Coefficient | scientometrics.c |
| Erdos Number (BFS) | scientometrics.c |
| Physicist Influence Ranking | physics_history.c |

## L6 Canonical Systems (Complete ✅)
| System | Location |
|--------|----------|
| Copernican Revolution Simulation | paradigm_model.c + paradigm_shift_demo.c |
| Relativity Revolution Simulation | paradigm_model.c + paradigm_shift_demo.c |
| Quantum Mechanics Revolution Simulation | paradigm_model.c + paradigm_shift_demo.c |
| Chicago Piano Tuners Problem | fermi_estimation.c + fermi_estimation_demo.c |
| Earth Grains of Sand Problem | fermi_estimation.c + fermi_estimation_demo.c |
| Lifetime Heartbeats Problem | fermi_estimation.c + fermi_estimation_demo.c |
| Caesar's Last Breath Problem | fermi_estimation.c + fermi_estimation_demo.c |
| Hydrogen Force Ratio Problem | fermi_estimation.c + fermi_estimation_demo.c |
| Lindley's Paradox | bayesian_confirmation.c + bayesian_theory_comparison.c |
| Laplace's Sunrise Problem | bayesian_confirmation.c + bayesian_theory_comparison.c |
| Default Physics Timeline (3000yr) | physics_history.c |

## L7 Applications (Partial+ ✅ — 7 applications)
| Application | Location |
|-------------|----------|
| Nuclear Dispersion (Fukushima) | fermi_estimation.c |
| GPS Relativistic Correction | fermi_estimation.c + fermi_estimation_demo.c |
| Mars Sample Return Mass | fermi_estimation.c |
| Tesla Battery Lithium Demand | fermi_estimation.c |
| Boeing 747 Lift | fermi_estimation.c + fermi_estimation_demo.c |
| Apollo Lunar Lander Fuel | fermi_estimation.c |
| Bayesian Meta-Analysis | bayesian_confirmation.c + bayesian_theory_comparison.c |
| Altmetrics | scientometrics.c |
| Emerging Topic Prediction | scientometrics.c |
| Fine-Tuning Bayesian Analysis | bayesian_confirmation.c + bayesian_theory_comparison.c |

## L8 Advanced Topics (Partial+ ✅ — 4 implementations)
| Topic | Location |
|-------|----------|
| Dirichlet Process Prior | bayesian_confirmation.c |
| Girvan-Newman Community Detection | scientometrics.c |
| Scaling Laws | fermi_estimation.c |
| Critical Scaling Exponents | fermi_estimation.c |
| Multiscale Fermi Estimation | fermi_estimation.c |
| Multi-body Paradigm Competition | paradigm_model.c |

## L9 Research Frontiers (Partial ✅ — documented)
| Topic | Notes |
|-------|-------|
| Metascience & Replication Crisis | reproducibility_crisis_index in scientific_methodology.c |
| AI-driven Scientific Discovery | Documented as research frontier |
| Quantum Foundations & Measurement | Referenced in paradigm_model.c |
