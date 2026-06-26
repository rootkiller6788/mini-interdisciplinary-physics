/**
 * paradigm_shift_demo.c — 库恩范式转换端到端示例
 *
 * 知识点: L6 Canonical Problems — 科学革命的历史模拟
 * 模拟：从牛顿力学到量子力学的完整范式转换过程
 * 包含：危机积累 → 革命触发 → Logistic接受扩散
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../include/physics_history.h"
#include "../include/paradigm_model.h"

int main(void)
{
    physics_timeline_t timeline;
    paradigm_competition_t qm_rev, rel_rev;
    int i;
    int ranked[50];

    printf("=================================================\n");
    printf("  Kuhn's Paradigm Shift Model — End-to-End Demo\n");
    printf("=================================================\n\n");

    /* ─── 1. 构建物理学史时间线 ─── */
    printf("[1] Building physics history timeline (3000 years)...\n");
    timeline_init(&timeline);
    timeline_build_default(&timeline);

    printf("    Physicists: %d\n", timeline.num_physicists);
    printf("    Discoveries: %d\n", timeline.num_discoveries);
    printf("    Paradigms: %d\n", timeline.num_paradigms);
    printf("    Research Programmes: %d\n", timeline.num_programs);

    /* ─── 2. 显示各时期物理学家分布 ─── */
    printf("\n[2] Physicist distribution by epoch:\n");
    for (i = 0; i < PHYS_EPOCH_COUNT; i++) {
        int count = timeline_count_epoch(&timeline, (physics_epoch_t)i);
        printf("    %-15s: %d\n", physics_epoch_to_string((physics_epoch_t)i), count);
    }

    /* ─── 3. 显示各物理学分支发现密度 ─── */
    printf("\n[3] Discovery density (17th century): %.2f discoveries/decade\n",
           compute_century_discovery_density(&timeline, 1600, 1699));
    printf("    Discovery density (20th century): %.2f discoveries/decade\n",
           compute_century_discovery_density(&timeline, 1900, 1999));

    /* ─── 4. 模拟量子力学革命 ─── */
    printf("\n[4] Simulating Quantum Mechanics Revolution...\n");
    simulate_quantum_revolution(&qm_rev);
    printf("    Old paradigm: %s\n", qm_rev.old_paradigm.name);
    printf("    Old crisis level: %.2f\n", qm_rev.old_paradigm.crisis_level);
    printf("    Old anomalies: %d\n", qm_rev.old_paradigm.num_anomalies);
    printf("    New paradigm: %s\n", qm_rev.new_paradigm.name);
    printf("    Revolution year: %d\n", qm_rev.revolution_year);
    printf("    Acceptance rate: %.2f (%.0f%%)\n",
           qm_rev.acceptance_rate, qm_rev.acceptance_rate * 100.0);

    /* ─── 5. 模拟相对论革命 ─── */
    printf("\n[5] Simulating Relativity Revolution...\n");
    simulate_relativity_revolution(&rel_rev);
    printf("    Old paradigm: %s\n", rel_rev.old_paradigm.name);
    printf("    Old crisis level: %.2f\n", rel_rev.old_paradigm.crisis_level);
    printf("    New paradigm: %s\n", rel_rev.new_paradigm.name);
    printf("    Revolution year: %d\n", rel_rev.revolution_year);
    printf("    Acceptance rate: %.2f (%.0f%%)\n",
           rel_rev.acceptance_rate, rel_rev.acceptance_rate * 100.0);

    /* ─── 6. 不可通约性评估 ─── */
    printf("\n[6] Incommensurability between paradigms:\n");
    {
        double sim_cq = compute_kuhnian_exemplar_similarity(
            &qm_rev.old_paradigm, &qm_rev.new_paradigm);
        double incomm_cq = compute_incommensurability_index(sim_cq);
        printf("    Classical vs Quantum:    incommensurability = %.3f\n", incomm_cq);

        double sim_nr = compute_kuhnian_exemplar_similarity(
            &rel_rev.old_paradigm, &rel_rev.new_paradigm);
        double incomm_nr = compute_incommensurability_index(sim_nr);
        printf("    Newtonian vs Relativity: incommensurability = %.3f\n", incomm_nr);
    }

    /* ─── 7. 范式转换似然性 ─── */
    printf("\n[7] Paradigm shift likelihood (logistic model):\n");
    for (i = 0; i <= 10; i++) {
        double c = i / 10.0;
        double lik = compute_paradigm_shift_likelihood(c, 1.0, 10.0, 0.5);
        printf("    crisis=%.1f, alt_quality=1.0 → P(shift)=%.4f\n", c, lik);
    }

    /* ─── 8. 物理学家影响力排名 (Top 10) ─── */
    printf("\n[8] Top 10 most influential physicists:\n");
    {
        int n = rank_physicists_by_influence(&timeline, ranked, 10);
        for (i = 0; i < n; i++) {
            int idx = ranked[i];
            printf("    %2d. %-25s (%d–%d)  works=%d  students=%d  epoch=%s\n",
                   i+1,
                   timeline.physicists[idx].name,
                   timeline.physicists[idx].birth_year,
                   timeline.physicists[idx].death_year,
                   timeline.physicists[idx].num_major_works,
                   timeline.physicists[idx].num_doctoral_students,
                   physics_epoch_to_string(timeline.physicists[idx].epoch));
        }
    }

    /* ─── 9. 异常触发检测 ─── */
    printf("\n[9] Kuhn anomaly trigger detection:\n");
    {
        int trigger = timeline_find_kuhn_anomaly_trigger(
            &qm_rev.old_paradigm, qm_rev.old_paradigm.num_anomalies);
        printf("    Classical physics: %d anomalies → trigger=%s\n",
               qm_rev.old_paradigm.num_anomalies,
               trigger ? "YES (revolution threshold reached)" : "no");
    }

    /* ─── 10. 研究纲领评估 ─── */
    printf("\n[10] Lakatosian research programme assessment:\n");
    for (i = 0; i < timeline.num_programs; i++) {
        int assessment = research_program_assess(&timeline.programs[i]);
        printf("    %-40s: %s\n",
               timeline.programs[i].name,
               assessment > 0 ? "PROGRESSIVE (advancing)" :
               assessment < 0 ? "DEGENERATING (in decline)" : "STAGNANT");
    }

    printf("\n=================================================\n");
    printf("  Demo complete.\n");
    printf("=================================================\n");

    timeline_free(&timeline);
    return 0;
}