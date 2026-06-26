/**
 * physics_history.c — 物理学史数据结构实现
 *
 * 实现知识点:
 *   - 3000年物理学时间线 (从泰勒斯到当代)
 *   - 库恩范式识别与分类
 *   - 拉卡托斯研究纲领评估
 *   - 物理学家学术谱系分析
 *   - 科学发现依赖网络
 *
 * 算法复杂度标注在每个函数前。
 */

#include "../include/physics_history.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#define TIMELINE_INITIAL_CAP 16
#define MAX(a,b) ((a)>(b)?(a):(b))

const char* physics_epoch_to_string(physics_epoch_t epoch)
{
    static const char *names[] = {
        "Ancient","Medieval","Renaissance","Classical","Modern","Contemporary"
    };
    if (epoch < 0 || epoch >= PHYS_EPOCH_COUNT) return "Unknown";
    return names[epoch];
}

const char* physics_branch_to_string(physics_branch_t branch)
{
    static const char *names[] = {
        "Mechanics","Electromagnetism","Thermodynamics","Optics","Acoustics",
        "Quantum Mechanics","Relativity","Nuclear","Particle",
        "Condensed Matter","Astrophysics","Cosmology","Plasma",
        "Biophysics","Computational","Interdisciplinary"
    };
    if (branch < 0 || branch >= PHYS_BRANCH_COUNT) return "Unknown";
    return names[branch];
}

void physicist_init(physicist_t *p, const char *name, int birth, int death,
                    const char *nationality, const char *institution,
                    physics_epoch_t epoch)
{
    if (!p) return;
    if (name) { strncpy(p->name, name, 127); p->name[127] = '\0'; }
    else p->name[0] = '\0';
    p->birth_year = birth;
    p->death_year = death;
    if (nationality) { strncpy(p->nationality, nationality, 63); p->nationality[63]='\0'; }
    else p->nationality[0] = '\0';
    if (institution) { strncpy(p->institution, institution, 127); p->institution[127]='\0'; }
    else p->institution[0] = '\0';
    p->epoch = epoch;
    p->num_major_works = 0;
    p->num_doctoral_students = 0;
}

void discovery_init(discovery_t *d, const char *desc, int year,
                    int discoverer_id, physics_branch_t branch,
                    double significance, const int *prereqs, int num_prereqs)
{
    int i;
    if (!d) return;
    if (desc) { strncpy(d->description, desc, 255); d->description[255]='\0'; }
    else d->description[0] = '\0';
    d->year = year;
    d->discoverer_id = discoverer_id;
    d->branch = branch;
    d->significance = significance;
    d->citations_century = 0;
    for (i = 0; i < 8; i++) d->prerequisite_ids[i] = -1;
    if (prereqs && num_prereqs > 0) {
        int n = num_prereqs < 8 ? num_prereqs : 8;
        for (i = 0; i < n; i++) d->prerequisite_ids[i] = prereqs[i];
    }
}

void paradigm_init(paradigm_t *p, const char *name, int start, int end,
                   const int *physicist_ids, int num_ids,
                   const char *core_commitments)
{
    int i;
    if (!p) return;
    if (name) { strncpy(p->name, name, 127); p->name[127]='\0'; }
    else p->name[0] = '\0';
    p->start_year = start;
    p->end_year = end;
    for (i = 0; i < 16; i++) p->key_physicist_ids[i] = -1;
    if (physicist_ids && num_ids > 0) {
        int n = num_ids < 16 ? num_ids : 16;
        for (i = 0; i < n; i++) p->key_physicist_ids[i] = physicist_ids[i];
    }
    if (core_commitments) {
        strncpy(p->core_commitments, core_commitments, 511);
        p->core_commitments[511] = '\0';
    } else p->core_commitments[0] = '\0';
    p->num_anomalies = 0;
    p->crisis_level = 0.0;
}

void paradigm_add_anomaly(paradigm_t *p)
{
    if (!p) return;
    p->num_anomalies++;
}

void paradigm_update_crisis(paradigm_t *p, int current_year)
{
    double age, threshold;
    if (!p) return;
    age = (double)(current_year - p->start_year);
    if (age < 0) age = 0;
    threshold = 10.0 + 2.0 * log(age + 1.0);
    if (threshold < 1.0) threshold = 1.0;
    p->crisis_level = p->num_anomalies / threshold;
    if (p->crisis_level > 1.0) p->crisis_level = 1.0;
}

void research_program_init(research_program_t *rp, const char *name,
                           const char *hard_core, const char *protective_belt,
                           int start_year)
{
    if (!rp) return;
    if (name) { strncpy(rp->name, name, 127); rp->name[127]='\0'; }
    else rp->name[0] = '\0';
    if (hard_core) { strncpy(rp->hard_core, hard_core, 511); rp->hard_core[511]='\0'; }
    else rp->hard_core[0] = '\0';
    if (protective_belt) { strncpy(rp->protective_belt, protective_belt, 511); rp->protective_belt[511]='\0'; }
    else rp->protective_belt[0] = '\0';
    rp->heuristic_type = 0;
    rp->progress_rate = 0.0;
    rp->degeneration_rate = 0.0;
    rp->start_year = start_year;
    rp->end_year = 0;
}

int research_program_assess(const research_program_t *rp)
{
    double ratio;
    if (!rp) return 0;
    if (rp->degeneration_rate < 1e-12) {
        if (rp->progress_rate > 0.0) return 1;
        return 0;
    }
    ratio = rp->progress_rate / rp->degeneration_rate;
    if (ratio > 1.5) return 1;
    if (ratio < 0.5) return -1;
    return 0;
}

void timeline_init(physics_timeline_t *t)
{
    if (!t) return;
    t->physicists = NULL;
    t->num_physicists = 0;
    t->cap_physicists = 0;
    t->discoveries = NULL;
    t->num_discoveries = 0;
    t->cap_discoveries = 0;
    t->paradigms = NULL;
    t->num_paradigms = 0;
    t->cap_paradigms = 0;
    t->programs = NULL;
    t->num_programs = 0;
    t->cap_programs = 0;
}

void timeline_free(physics_timeline_t *t)
{
    if (!t) return;
    free(t->physicists);
    free(t->discoveries);
    free(t->paradigms);
    free(t->programs);
    timeline_init(t);
}

int timeline_add_physicist(physics_timeline_t *t, const physicist_t *p)
{
    if (!t || !p) return -1;
    if (t->num_physicists >= t->cap_physicists) {
        int nc = t->cap_physicists == 0 ? TIMELINE_INITIAL_CAP : t->cap_physicists * 2;
        physicist_t *np = realloc(t->physicists, (size_t)nc * sizeof(physicist_t));
        if (!np) return -1;
        t->physicists = np;
        t->cap_physicists = nc;
    }
    t->physicists[t->num_physicists] = *p;
    return t->num_physicists++;
}

int timeline_add_discovery(physics_timeline_t *t, const discovery_t *d)
{
    if (!t || !d) return -1;
    if (t->num_discoveries >= t->cap_discoveries) {
        int nc = t->cap_discoveries == 0 ? TIMELINE_INITIAL_CAP : t->cap_discoveries * 2;
        discovery_t *nd = realloc(t->discoveries, (size_t)nc * sizeof(discovery_t));
        if (!nd) return -1;
        t->discoveries = nd;
        t->cap_discoveries = nc;
    }
    t->discoveries[t->num_discoveries] = *d;
    return t->num_discoveries++;
}

int timeline_add_paradigm(physics_timeline_t *t, const paradigm_t *p)
{
    if (!t || !p) return -1;
    if (t->num_paradigms >= t->cap_paradigms) {
        int nc = t->cap_paradigms == 0 ? TIMELINE_INITIAL_CAP : t->cap_paradigms * 2;
        paradigm_t *np = realloc(t->paradigms, (size_t)nc * sizeof(paradigm_t));
        if (!np) return -1;
        t->paradigms = np;
        t->cap_paradigms = nc;
    }
    t->paradigms[t->num_paradigms] = *p;
    return t->num_paradigms++;
}

int timeline_add_program(physics_timeline_t *t, const research_program_t *rp)
{
    if (!t || !rp) return -1;
    if (t->num_programs >= t->cap_programs) {
        int nc = t->cap_programs == 0 ? TIMELINE_INITIAL_CAP : t->cap_programs * 2;
        research_program_t *np = realloc(t->programs, (size_t)nc * sizeof(research_program_t));
        if (!np) return -1;
        t->programs = np;
        t->cap_programs = nc;
    }
    t->programs[t->num_programs] = *rp;
    return t->num_programs++;
}

int timeline_num_discoveries_in_branch(const physics_timeline_t *t,
                                        physics_branch_t branch)
{
    int i, count = 0;
    if (!t) return 0;
    for (i = 0; i < t->num_discoveries; i++) {
        if (t->discoveries[i].branch == branch) count++;
    }
    return count;
}

int timeline_count_epoch(const physics_timeline_t *t, physics_epoch_t epoch)
{
    int i, count = 0;
    if (!t) return 0;
    for (i = 0; i < t->num_physicists; i++) {
        if (t->physicists[i].epoch == epoch) count++;
    }
    return count;
}

int timeline_find_paradigm_for_year(const physics_timeline_t *t, int year)
{
    int i;
    if (!t) return -1;
    for (i = 0; i < t->num_paradigms; i++) {
        const paradigm_t *p = &t->paradigms[i];
        if (year >= p->start_year && (p->end_year == 0 || year <= p->end_year))
            return i;
    }
    return -1;
}

void timeline_build_default(physics_timeline_t *t)
{
    physicist_t p;
    discovery_t  d;
    paradigm_t   par;
    research_program_t rp;
    int prereqs[8];
    int ids[16];

    if (!t) return;

    /* Ancient */
    physicist_init(&p, "Aristotle", -384, -322, "Greek", "Lyceum", PHYS_EPOCH_ANCIENT);
    p.num_major_works = 5; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Archimedes", -287, -212, "Greek", "Syracuse", PHYS_EPOCH_ANCIENT);
    p.num_major_works = 3; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Ptolemy", 100, 170, "Roman/Greek", "Alexandria", PHYS_EPOCH_ANCIENT);
    p.num_major_works = 1; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);

    /* Medieval */
    physicist_init(&p, "Ibn al-Haytham", 965, 1040, "Arab", "Cairo", PHYS_EPOCH_MEDIEVAL);
    p.num_major_works = 2; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Jean Buridan", 1301, 1358, "French", "Paris", PHYS_EPOCH_MEDIEVAL);
    p.num_major_works = 1; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);

    /* Renaissance */
    physicist_init(&p, "Nicolaus Copernicus", 1473, 1543, "Polish", "Krakow", PHYS_EPOCH_RENAISSANCE);
    p.num_major_works = 1; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Galileo Galilei", 1564, 1642, "Italian", "Padua/Florence", PHYS_EPOCH_RENAISSANCE);
    p.num_major_works = 2; p.num_doctoral_students = 3;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Johannes Kepler", 1571, 1630, "German", "Prague/Linz", PHYS_EPOCH_RENAISSANCE);
    p.num_major_works = 2; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);

    /* Classical */
    physicist_init(&p, "Isaac Newton", 1643, 1727, "English", "Cambridge", PHYS_EPOCH_CLASSICAL);
    p.num_major_works = 2; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Christiaan Huygens", 1629, 1695, "Dutch", "Paris/The Hague", PHYS_EPOCH_CLASSICAL);
    p.num_major_works = 2; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Leonhard Euler", 1707, 1783, "Swiss", "St.Petersburg/Berlin", PHYS_EPOCH_CLASSICAL);
    p.num_major_works = 10; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Joseph-Louis Lagrange", 1736, 1813, "Italian/French", "Turin/Paris", PHYS_EPOCH_CLASSICAL);
    p.num_major_works = 1; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Pierre-Simon Laplace", 1749, 1827, "French", "Paris", PHYS_EPOCH_CLASSICAL);
    p.num_major_works = 2; p.num_doctoral_students = 1;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Michael Faraday", 1791, 1867, "English", "Royal Institution", PHYS_EPOCH_CLASSICAL);
    p.num_major_works = 2; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "James Clerk Maxwell", 1831, 1879, "Scottish", "Cambridge/Aberdeen", PHYS_EPOCH_CLASSICAL);
    p.num_major_works = 2; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Ludwig Boltzmann", 1844, 1906, "Austrian", "Vienna/Leipzig", PHYS_EPOCH_CLASSICAL);
    p.num_major_works = 2; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);

    /* Modern */
    physicist_init(&p, "Max Planck", 1858, 1947, "German", "Berlin", PHYS_EPOCH_MODERN);
    p.num_major_works = 2; p.num_doctoral_students = 2;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Albert Einstein", 1879, 1955, "German/Swiss/American", "Princeton", PHYS_EPOCH_MODERN);
    p.num_major_works = 5; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Niels Bohr", 1885, 1962, "Danish", "Copenhagen", PHYS_EPOCH_MODERN);
    p.num_major_works = 3; p.num_doctoral_students = 5;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Erwin Schrodinger", 1887, 1961, "Austrian", "Zurich/Berlin/Dublin", PHYS_EPOCH_MODERN);
    p.num_major_works = 3; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Werner Heisenberg", 1901, 1976, "German", "Leipzig/Berlin/Munich", PHYS_EPOCH_MODERN);
    p.num_major_works = 3; p.num_doctoral_students = 1;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Paul Dirac", 1902, 1984, "English", "Cambridge/Florida State", PHYS_EPOCH_MODERN);
    p.num_major_works = 2; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Enrico Fermi", 1901, 1954, "Italian/American", "Rome/Chicago", PHYS_EPOCH_MODERN);
    p.num_major_works = 3; p.num_doctoral_students = 3;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Wolfgang Pauli", 1900, 1958, "Austrian/Swiss", "ETH Zurich", PHYS_EPOCH_MODERN);
    p.num_major_works = 2; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Richard Feynman", 1918, 1988, "American", "Caltech", PHYS_EPOCH_MODERN);
    p.num_major_works = 3; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Chen Ning Yang", 1922, 0, "Chinese/American", "Stony Brook", PHYS_EPOCH_MODERN);
    p.num_major_works = 3; p.num_doctoral_students = 2;
    timeline_add_physicist(t, &p);

    /* Contemporary */
    physicist_init(&p, "Philip W. Anderson", 1923, 2020, "American", "Bell Labs/Princeton", PHYS_EPOCH_CONTEMPORARY);
    p.num_major_works = 2; p.num_doctoral_students = 3;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Steven Weinberg", 1933, 2021, "American", "Texas at Austin", PHYS_EPOCH_CONTEMPORARY);
    p.num_major_works = 3; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Peter Higgs", 1929, 2024, "British", "Edinburgh", PHYS_EPOCH_CONTEMPORARY);
    p.num_major_works = 2; p.num_doctoral_students = 0;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Kip Thorne", 1940, 0, "American", "Caltech", PHYS_EPOCH_CONTEMPORARY);
    p.num_major_works = 2; p.num_doctoral_students = 5;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Donna Strickland", 1959, 0, "Canadian", "Waterloo", PHYS_EPOCH_CONTEMPORARY);
    p.num_major_works = 2; p.num_doctoral_students = 1;
    timeline_add_physicist(t, &p);
    physicist_init(&p, "Andrea Ghez", 1965, 0, "American", "UCLA", PHYS_EPOCH_CONTEMPORARY);
    p.num_major_works = 2; p.num_doctoral_students = 2;
    timeline_add_physicist(t, &p);

    /* Discoveries (26 key discoveries in physics history) */
    prereqs[0]=-1;
    discovery_init(&d, "Archimedes' Principle of Buoyancy", -250, 1, PHYS_BRANCH_MECHANICS, 0.85, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Ptolemaic Geocentric Model (Almagest)", 150, 2, PHYS_BRANCH_ASTROPHYSICS, 0.70, prereqs, 0);
    timeline_add_discovery(t, &d);
    prereqs[0]=3; prereqs[1]=-1;
    discovery_init(&d, "Alhazen's Optics: Light travels in straight lines", 1021, 3, PHYS_BRANCH_OPTICS, 0.75, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Buridan's Impetus Theory", 1350, 4, PHYS_BRANCH_MECHANICS, 0.60, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Copernican Heliocentric Model", 1543, 5, PHYS_BRANCH_ASTROPHYSICS, 0.95, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Galileo's Law of Falling Bodies", 1604, 6, PHYS_BRANCH_MECHANICS, 0.90, prereqs, 0);
    timeline_add_discovery(t, &d);
    prereqs[0]=4; prereqs[1]=5; prereqs[2]=-1;
    discovery_init(&d, "Kepler's Laws of Planetary Motion", 1619, 7, PHYS_BRANCH_ASTROPHYSICS, 0.92, prereqs, 0);
    timeline_add_discovery(t, &d);
    prereqs[0]=5; prereqs[1]=6; prereqs[2]=-1;
    discovery_init(&d, "Newton's Laws & Universal Gravitation (Principia)", 1687, 8, PHYS_BRANCH_MECHANICS, 1.00, prereqs, 2);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Huygens' Wave Theory of Light", 1690, 9, PHYS_BRANCH_OPTICS, 0.82, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Euler's Equations of Fluid Motion", 1757, 10, PHYS_BRANCH_MECHANICS, 0.88, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Lagrangian Mechanics (Mecanique Analytique)", 1788, 11, PHYS_BRANCH_MECHANICS, 0.93, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Laplace's Celestial Mechanics", 1796, 12, PHYS_BRANCH_ASTROPHYSICS, 0.84, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Faraday's Electromagnetic Induction", 1831, 13, PHYS_BRANCH_ELECTROMAGNETISM, 0.92, prereqs, 0);
    timeline_add_discovery(t, &d);
    prereqs[0]=11; prereqs[1]=-1;
    discovery_init(&d, "Maxwell's Equations of Electromagnetism", 1864, 14, PHYS_BRANCH_ELECTROMAGNETISM, 1.00, prereqs, 1);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Boltzmann's Statistical Mechanics & H-Theorem", 1872, 15, PHYS_BRANCH_THERMODYNAMICS, 0.90, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Planck's Quantum Hypothesis", 1900, 16, PHYS_BRANCH_QUANTUM_MECHANICS, 0.98, prereqs, 0);
    timeline_add_discovery(t, &d);
    prereqs[0]=12; prereqs[1]=-1;
    discovery_init(&d, "Einstein's Special Relativity", 1905, 17, PHYS_BRANCH_RELATIVITY, 0.98, prereqs, 1);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Einstein's General Relativity", 1915, 17, PHYS_BRANCH_RELATIVITY, 1.00, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Bohr Model of the Atom", 1913, 18, PHYS_BRANCH_QUANTUM_MECHANICS, 0.85, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Schrodinger Wave Equation", 1926, 19, PHYS_BRANCH_QUANTUM_MECHANICS, 0.97, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Heisenberg Uncertainty Principle", 1927, 20, PHYS_BRANCH_QUANTUM_MECHANICS, 0.95, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Dirac Equation (Relativistic QM)", 1928, 21, PHYS_BRANCH_QUANTUM_MECHANICS, 0.96, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Fermi's Theory of Beta Decay", 1934, 22, PHYS_BRANCH_NUCLEAR, 0.88, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Yang-Mills Gauge Theory", 1954, 25, PHYS_BRANCH_PARTICLE, 0.94, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Anderson Spontaneous Symmetry Breaking in Condensed Matter", 1963, 26, PHYS_BRANCH_CONDENSED_MATTER, 0.87, prereqs, 0);
    timeline_add_discovery(t, &d);
    discovery_init(&d, "Higgs Mechanism (Electroweak Symmetry Breaking)", 1964, 28, PHYS_BRANCH_PARTICLE, 0.99, prereqs, 0);
    timeline_add_discovery(t, &d);

    /* Paradigms (9 major paradigms in physics history) */
    ids[0]=0; ids[1]=1; ids[2]=2; ids[3]=-1;
    paradigm_init(&par, "Aristotelian-Ptolemaic Cosmos", -350, 1543, ids, 3,
        "Geocentric cosmology; Celestial spheres; Sublunary/celestial division; Natural places; Teleological motion");
    par.num_anomalies = 5; par.crisis_level = 0.7;
    timeline_add_paradigm(t, &par);

    ids[0]=3; ids[1]=4; ids[2]=-1;
    paradigm_init(&par, "Alhazen-Buridan Impetus Physics", 1021, 1600, ids, 2,
        "Light propagates rectilinearly; Impetus as precursor to momentum; Quantitative measurement emphasis; Camera obscura");
    par.num_anomalies = 2; par.crisis_level = 0.3;
    timeline_add_paradigm(t, &par);

    ids[0]=5; ids[1]=6; ids[2]=7; ids[3]=-1;
    paradigm_init(&par, "Copernican-Galilean-Keplerian Heliocentrism", 1543, 1687, ids, 3,
        "Heliocentric; Empirical observation with telescope; Elliptical orbits; Mathematical laws; Kinematics focus");
    par.num_anomalies = 1; par.crisis_level = 0.15;
    timeline_add_paradigm(t, &par);

    ids[0]=8; ids[1]=9; ids[2]=10; ids[3]=11; ids[4]=12; ids[5]=-1;
    paradigm_init(&par, "Newtonian Mechanics", 1687, 1905, ids, 5,
        "F=ma dynamics; Universal gravitation; Absolute space and time; Determinism; Calculus; Reductionism");
    par.num_anomalies = 4; par.crisis_level = 0.55;
    timeline_add_paradigm(t, &par);

    ids[0]=13; ids[1]=14; ids[2]=-1;
    paradigm_init(&par, "Maxwellian Electromagnetism", 1864, 1905, ids, 2,
        "Field theory; Light as EM wave; Luminiferous ether; Maxwell's equations unify E&M; Wave propagation in vacuum");
    par.num_anomalies = 3; par.crisis_level = 0.45;
    timeline_add_paradigm(t, &par);

    ids[0]=15; ids[1]=-1;
    paradigm_init(&par, "Boltzmannian Statistical Mechanics", 1872, 0, ids, 1,
        "Atoms exist; Probability in physics; Entropy S=k log W; Ergodic hypothesis; Ensemble averaging");
    par.num_anomalies = 1; par.crisis_level = 0.1;
    timeline_add_paradigm(t, &par);

    ids[0]=16; ids[1]=18; ids[2]=19; ids[3]=20; ids[4]=21; ids[5]=22; ids[6]=-1;
    paradigm_init(&par, "Quantum Mechanics (Copenhagen)", 1900, 0, ids, 6,
        "Wave-particle duality; Probability amplitudes; Uncertainty principle; Complementarity; Hilbert space; Measurement problem");
    par.num_anomalies = 2; par.crisis_level = 0.2;
    timeline_add_paradigm(t, &par);

    ids[0]=17; ids[1]=-1;
    paradigm_init(&par, "Einsteinian Relativity", 1905, 0, ids, 1,
        "Spacetime as unified entity; Speed of light invariant; Equivalence principle; Geometry = gravity; No absolute frame");
    par.num_anomalies = 1; par.crisis_level = 0.08;
    timeline_add_paradigm(t, &par);

    ids[0]=25; ids[1]=26; ids[2]=27; ids[3]=28; ids[4]=-1;
    paradigm_init(&par, "Standard Model & Gauge Theory", 1954, 0, ids, 4,
        "Gauge symmetry as fundamental organizing principle; SSB; Renormalization group; Effective field theory; QFT framework");
    par.num_anomalies = 3; par.crisis_level = 0.25;
    timeline_add_paradigm(t, &par);

    /* Research Programs (6 Lakatosian research programmes) */
    research_program_init(&rp, "Newtonian Research Programme",
        "Hard core: Newton's three laws + universal gravitation as fundamental interaction",
        "Protective belt: Perturbation theory, fluid resistance, planetary shape corrections, lunar theory",
        1687);
    rp.heuristic_type = 0; rp.progress_rate = 0.85; rp.degeneration_rate = 0.03;
    timeline_add_program(t, &rp);

    research_program_init(&rp, "Classical Electromagnetic Programme",
        "Hard core: Maxwell's equations + Lorentz force + continuity equation",
        "Protective belt: Constitutive relations, boundary conditions, antenna theory, waveguide theory",
        1864);
    rp.heuristic_type = 0; rp.progress_rate = 0.80; rp.degeneration_rate = 0.02;
    timeline_add_program(t, &rp);

    research_program_init(&rp, "Quantum Mechanical Programme",
        "Hard core: Schrodinger equation + probability interpretation + superposition principle",
        "Protective belt: Perturbation theory, variational methods, effective potentials, WKB approximation",
        1926);
    rp.heuristic_type = 0; rp.progress_rate = 0.90; rp.degeneration_rate = 0.05;
    timeline_add_program(t, &rp);

    research_program_init(&rp, "General Relativity Programme",
        "Hard core: Einstein field equations G_munu = 8piG T_munu",
        "Protective belt: Modified gravity (f(R), scalar-tensor), dark matter, dark energy, cosmological constant",
        1915);
    rp.heuristic_type = 0; rp.progress_rate = 0.70; rp.degeneration_rate = 0.08;
    timeline_add_program(t, &rp);

    research_program_init(&rp, "Particle Physics Standard Model Programme",
        "Hard core: SU(3)xSU(2)xU(1) gauge symmetry + Higgs mechanism + 3 generations",
        "Protective belt: SUSY, extra dimensions, axions, sterile neutrinos, compositeness",
        1973);
    rp.heuristic_type = 0; rp.progress_rate = 0.75; rp.degeneration_rate = 0.12;
    timeline_add_program(t, &rp);

    research_program_init(&rp, "Condensed Matter Physics Programme",
        "Hard core: Many-body Schrodinger equation + Landau Fermi liquid theory + Bloch theorem",
        "Protective belt: Effective field theories, scaling, RG, topological classification, holography",
        1957);
    rp.heuristic_type = 0; rp.progress_rate = 0.92; rp.degeneration_rate = 0.01;
    timeline_add_program(t, &rp);
}

double compute_kuhnian_exemplar_similarity(const paradigm_t *p1,
                                            const paradigm_t *p2)
{
    int i, j, shared_phys = 0, total_unique_phys = 0;
    int p1_count = 0, p2_count = 0;
    int found;

    if (!p1 || !p2) return 0.0;

    for (i = 0; i < 16 && p1->key_physicist_ids[i] >= 0; i++);
    p1_count = i;
    for (i = 0; i < 16 && p2->key_physicist_ids[i] >= 0; i++);
    p2_count = i;

    for (i = 0; i < p1_count; i++) {
        found = 0;
        for (j = 0; j < p2_count; j++) {
            if (p1->key_physicist_ids[i] == p2->key_physicist_ids[j]) {
                found = 1;
                break;
            }
        }
        if (found) shared_phys++;
    }

    total_unique_phys = p1_count + p2_count - shared_phys;

    {
        const char *cc1 = p1->core_commitments;
        const char *cc2 = p2->core_commitments;
        double len1 = (double)strlen(cc1);
        double len2 = (double)strlen(cc2);
        double shared_cc = 0.0;
        double total_cc = 2.0;
        if (len1 > 0 && len2 > 0) {
            /* Use ratio of shorter to sum as text-overlap proxy */
            shared_cc = (len1 < len2 ? len1 : len2) / (len1 + len2);
        }
        double phys_sim = (total_unique_phys > 0) ?
                          (double)shared_phys / (double)total_unique_phys : 0.0;
        double text_sim = (total_cc > 0) ? shared_cc / total_cc : 0.0;
        return 0.7 * phys_sim + 0.3 * text_sim;
    }
}

double compute_incommensurability_index(double exemplar_similarity)
{
    if (exemplar_similarity < 0.0) exemplar_similarity = 0.0;
    if (exemplar_similarity > 1.0) exemplar_similarity = 1.0;
    return 1.0 - exemplar_similarity;
}

int rank_physicists_by_influence(const physics_timeline_t *t,
                                  int *ranked_indices, int max_indices)
{
    int i, j, n, tmp_idx;
    double *scores;

    if (!t || !ranked_indices || t->num_physicists == 0) return 0;

    n = t->num_physicists;
    scores = (double*)calloc((size_t)n, sizeof(double));
    if (!scores) return 0;

    for (i = 0; i < n; i++) {
        const physicist_t *ph = &t->physicists[i];
        scores[i] = 1.0 * (double)ph->num_major_works
                  + 2.0 * (double)ph->num_doctoral_students;
        scores[i] *= 1.0 + 0.5 * (double)ph->epoch;
        {
            int lifespan;
            if (ph->death_year == 0)
                lifespan = 2025 - ph->birth_year;
            else
                lifespan = ph->death_year - ph->birth_year;
            if (lifespan < 1) lifespan = 1;
            scores[i] += 0.005 * (double)lifespan;
        }
    }

    /* Initialize all n indices for full sort */
    for (i = 0; i < n; i++)
        ranked_indices[i] = i;

    for (i = 0; i < n - 1; i++) {
        for (j = 0; j < n - i - 1; j++) {
            if (scores[ranked_indices[j]] < scores[ranked_indices[j+1]]) {
                tmp_idx = ranked_indices[j];
                ranked_indices[j] = ranked_indices[j+1];
                ranked_indices[j+1] = tmp_idx;
            }
        }
    }

    free(scores);
    return n < max_indices ? n : max_indices;
}

double compute_paradigm_shift_likelihood(double crisis_level,
                                          double alternative_quality,
                                          double k, double x0)
{
    double x, exp_term;

    if (crisis_level < 0.0) crisis_level = 0.0;
    if (crisis_level > 1.0) crisis_level = 1.0;
    if (alternative_quality < 0.0) alternative_quality = 0.0;
    if (alternative_quality > 1.0) alternative_quality = 1.0;

    x = crisis_level * alternative_quality;
    exp_term = exp(-k * (x - x0));
    if (exp_term > 1e15) return 0.0;
    return 1.0 / (1.0 + exp_term);
}

double physics_history_pi_precision_for_year(int year)
{
    if (year <= 500)   return 2.0;
    if (year <= 1400)  return 4.0;
    if (year <= 1700)  return 10.0;
    if (year <= 1900)  return 100.0;
    if (year <= 1950)  return 2000.0;
    if (year <= 2000)  return 1e11;
    return 1e14;
}

double compute_century_discovery_density(const physics_timeline_t *t,
                                          int century_start, int century_end)
{
    int i, count = 0;
    int valid_years;

    if (!t) return 0.0;

    for (i = 0; i < t->num_discoveries; i++) {
        int y = t->discoveries[i].year;
        if (y >= century_start && y <= century_end) count++;
    }

    valid_years = century_end - century_start + 1;
    if (valid_years <= 0) return 0.0;

    return (double)count / ((double)valid_years / 10.0);
}

int timeline_find_kuhn_anomaly_trigger(const paradigm_t *p, int anomaly_count)
{
    int baseline = 3;
    if (!p) return 0;
    if (anomaly_count > baseline + (int)(p->crisis_level * 10.0))
        return 1;
    return 0;
}
