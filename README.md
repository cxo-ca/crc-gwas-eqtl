# 대장암 GWAS와 대장 조직 eQTL의 공위치 분석

**대장암 위험과 대장 조직의 유전자 발현은 같은 원인 변이를 공유할까?** 대장암 GWAS(GCST90129505)와 GTEx v8의 S상결장·횡행결장 eQTL을 베이지안 공위치 분석으로 비교했습니다. 변이 누락과 조직 차이, 한 구간에 존재할 수 있는 여러 신호가 결과에 미치는 영향을 검토합니다.

[2026-09-23 분석](docs/COLOC_RESULTS.md)에서 100개 유전자의 144개 유전자–조직 조합 중 **9개 유전자의 11개 조합**이 선별 기준을 충족했습니다. 세 가지 사전확률 설정 모두에서 원인 변이를 공유할 사후확률(PP.H4)이 0.8 이상이었습니다.

## 세 사례로 살펴본 공위치 근거

| 사례 | 관찰한 결과 | 다음 검증 |
| --- | --- | --- |
| [LMOD1](reports/candidate_peak_qc.md) | S상결장에서는 GWAS 1~24위 변이가 모두 빠져 25위부터 두 자료가 겹쳤습니다. | 공통 변이가 누락된 상위 신호를 얼마나 잘 대표하는지 집단별로 확인합니다. |
| [LINC02044](reports/tissue_signals.md#linc02044) | 같은 변이 3,248개를 비교해도 기본 PP.H4는 횡행결장 **97.9%**, S상결장 **10.7%**였습니다. | 조직별 검정력과 한 구간에 여러 발현 신호가 있을 가능성을 검토합니다. |
| [ACTR1B](reports/tissue_signals.md#actr1b) | 두 조직 모두 세 설정에서 PP.H4가 **99.6% 이상**이었습니다. | 발현 조절과 단백질 코딩 변이에 대한 근거를 구분해 평가합니다. |

[조직별 비교표](results/followup/tissue_signals.tsv)에는 기준을 충족하지 않은 LINC02044의 S상결장 결과도 담았습니다. 두 조직은 기증자가 겹칩니다. 조직 간 일치가 독립 재현을 뜻하지 않으며, 차이만으로 조직 특이성을 확정할 수 없습니다.

## 전체 후보와 해석 범위

| 기준을 충족한 조직 | 후보 유전자 |
| --- | --- |
| 두 조직 모두 | ACTR1B, ATF1 |
| S상결장만 | LMOD1, MZF1-AS1 |
| 횡행결장만 | COLCA1, COLCA2, LINC02044, LRP1, RP11-351I24.1 |

[144개 조합 중 137개](docs/PREVIOUS_STAGE_AUDIT.md)에서 구간 내 GWAS 1위 변이가 빠졌고, 후보 8개 구간 모두 상위 5개 변이가 빠졌습니다. [원논문과 대조한 누락 변이 31개](reports/candidate_peak_qc.md#원논문에서-확인한-변이별-품질)의 빈도와 대치 품질은 미확인입니다. 높은 PP.H4만으로 유전자 발현이 대장암 위험을 매개한다고 결론 내릴 수 없습니다.

[연구 계획](docs/ANALYSIS_PLAN.md) · [후보별 문헌과 가설](reports/candidate_followup.md) · [최종 보고서](reports/final_report.md) · [한 장 요약 PDF](reports/overview/research_overview.pdf) · [재현 안내](docs/REPRODUCIBILITY.md)
