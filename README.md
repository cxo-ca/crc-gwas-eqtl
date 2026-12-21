# 대장암 GWAS와 대장 조직 eQTL의 공위치 분석

대장암 위험과 대장 조직의 유전자 발현에 **같은 유전 변이**가 관여하는지 살펴봤습니다. 대장암 GWAS(GCST90129505)와 GTEx v8의 S상결장·횡행결장 자료를 비교했습니다.

100개 유전자에서 분석한 144개 유전자–조직 조합 중 **9개 유전자의 11개 조합**이 공위치 기준을 충족했습니다. 다만 후보가 있는 **8개 구간 모두 정제 GWAS에서 p값이 가장 작은 5개 변이가 분석에서 빠졌습니다.** 현재 결과만으로 원인 유전자를 확정할 수 없습니다.

[최종 보고서](reports/final_report.md) · [한 장 요약 PDF](reports/overview/research_overview.pdf) · [후보별 근거](reports/candidate_followup.md) · [재현 안내](docs/REPRODUCIBILITY.md)

## 조직별 후보

두 신호가 원인 변이를 공유할 사후확률(PP.H4)이 세 가지 사전확률 설정에서 모두 0.8 이상인 [조합](results/followup/group_review.tsv)을 선별했습니다.

| 기준을 충족한 조직 | 후보 유전자 |
| --- | --- |
| 두 조직 모두 | **ACTR1B**, **ATF1** |
| S상결장만 | LMOD1, MZF1-AS1 |
| 횡행결장만 | COLCA1, COLCA2, LINC02044, LRP1, RP11-351I24.1 |

두 조직은 기증자를 공유합니다. 한 조직에서만 기준을 충족해도 그 조직에만 효과가 있다고 단정할 수 없습니다.

## 선행연구와의 비교

[Chen 등(2024)의 표 3·4](https://doi.org/10.1038/s41467-024-47399-x)와 대조한 결과, ACTR1B·ATF1·LMOD1·LRP1이 표 4에 실려 있었습니다. 두 연구가 GWAS와 GTEx 자료를 공유하므로 독립 재현으로 볼 수 없습니다.

- **ACTR1B**는 네 후보 중 유일하게 논문과 대표 변이(`rs11692435`)가 일치했습니다.
- **ATF1**과 **LMOD1**에서는 논문의 변이가 공통 입력 중 GWAS p값이 가장 작은 변이와 일치했고, 공위치 모형의 대표 변이와는 달랐습니다. ATF1은 표 4에 메틸화 근거(mQTL)가 표시됐고 발현 근거(eQTL) 칸은 비어 있었습니다.

## 공통 입력의 한계와 다음 검증

[144개 조합 중 137개](docs/PREVIOUS_STAGE_AUDIT.md)에서 구간 내 GWAS 1위 변이가 빠졌습니다. [후보 8개 구간](reports/candidate_peak_qc.md)에서 분석에 포함된 가장 강한 GWAS 변이는 구간 전체에서 6~25위였습니다. **LMOD1**은 [1~24위의 좌표](results/followup/lmod1_coverage.tsv)가 모두 GTEx S상결장 자료에 없어 두 자료의 첫 공통 변이가 25위(`rs12137232`)였습니다.

[원논문 보충표](reports/candidate_peak_qc.md#원논문에서-확인한-변이별-품질)에서 구간 설정에 쓴 대조 변이 8개를 모두 찾았습니다. 반면 각 구간 1위와 LMOD1 1~24위에서 중복을 뺀 **누락 변이 31개**의 빈도와 대치 품질은 확인할 수 없었습니다. [다음 단계](docs/ANALYSIS_PLAN.md)에서는 유럽·동아시아 집단별 연관불균형(LD) 자료에 누락 변이와 공통 변이가 함께 있는지 확인합니다.

## 실행 환경과 재분석

2026-09-23에 R의 `coloc.abf`로 수행한 [432회 분석](results/final/final_summary.json)을 Python으로 재계산해 대조했습니다. 2026-12-17에 작성한 [9개 후보 문헌 비교표](results/followup/candidate_review.tsv)는 기존 결과를 사용했습니다. [실행 명령과 테스트 방법](docs/REPRODUCIBILITY.md)
