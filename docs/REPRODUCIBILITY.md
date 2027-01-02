# 대장암 공위치 분석 재현 안내

[연구 개요](../README.md) · [자료 출처](SOURCES.md) · [최종 보고서 생성](FINAL_REPORT.md) · [GitHub 공개 범위](GITHUB_PUBLICATION.md)

## 후보 비교표만 다시 만들기

Python 3.11 이상과 저장소에 포함된 세 입력 파일로 오프라인에서 실행할 수 있습니다. 프로젝트 루트에서 아래 명령을 실행합니다.

```powershell
py scripts/build_candidate_followup.py
```

[유전자별 후보](../results/final/candidates.tsv), [조합별 결과](../results/final/candidate_groups.tsv), [문헌 대조 입력](../data/curated/crc_finemapping_2024.tsv)을 읽어 [유전자 비교표](../results/followup/candidate_review.tsv), [조합별 검토표](../results/followup/group_review.tsv), [입력 SHA-256과 집계](../results/followup/summary.json)를 갱신합니다. 기존 공위치 모형은 다시 실행하지 않습니다. 입력 체크섬은 파일 바이트를 기준으로 하므로 줄바꿈 형식이 달라지면 값도 달라집니다.

## 세 유전자의 조직별 공위치 비교

프로젝트 루트에서 R 4.6.1과 `coloc` 5.2.3으로 실행했습니다. 아래의 R 모형 통합 검사용 환경을 그대로 사용할 수 있습니다. 분석 입력은 저장소에 포함돼 있습니다.

```powershell
Rscript --vanilla scripts/compare_tissue_signals.R
py -B -m unittest discover -s tests -p 'test_tissue_signals.py'
```

[R 코드](../scripts/compare_tissue_signals.R)는 [정렬 입력](../data/processed/harmonization/shared.aligned.tsv.gz)에서 [전체 조합 목록](../results/final/candidate_groups.tsv)의 구간·버전 포함 유전자 ID·조직으로 행을 찾습니다. LINC02044와 ACTR1B는 각각 S상결장과 횡행결장에 같은 변이와 GWAS 통계가 들어갔는지 대조합니다. LMOD1은 S상결장만 포함합니다.

`coloc.abf`로 p1과 p2는 10⁻⁴, p12는 10⁻⁶·10⁻⁵·10⁻⁴로 설정해 총 15회 다시 계산합니다. [기존 H0~H4](../results/coloc/20260923_094957_real/coloc_sensitivity.tsv) 및 H4 조건부 대표 변이와 일치하는지 확인한 뒤 [조직별 비교표](../results/followup/tissue_signals.tsv)와 아래 비교표를 씁니다. 표의 H0~H4는 검증한 기존 값을 사용합니다. `snp_pp_given_h4`는 H4를 가정할 때 대표 변이에 부여되는 확률이고, `eqtl_p_rank`는 공통 변이 중 대표 변이보다 eQTL p값이 작은 변이 수에 1을 더한 값입니다.

[LINC02044 비교표](../results/followup/linc02044_precision.tsv)는 네 변이와 두 조직의 8행입니다. 각 조직에서 공통 입력 3,248개 전체로 모형을 적합한 뒤 표시할 네 변이를 고릅니다. `rs2293560`은 C/T, 나머지 세 변이는 A/G 순서로 다른 대립유전자와 효과 대립유전자를 확인합니다. `expression_n`과 `sdY`는 [GTEx v8 발현 행렬의 표본 수와 표준편차](../data/processed/acquisition/gtex_expression_sdY.tsv)입니다. 변이별 대립유전자 수는 [수집 자료](../data/processed/acquisition/eqtl.regional.tsv.gz)에서 헤더를 제외한 1번부터 시작하는 `eqtl_source_row`로 확인합니다. 같은 키로 정렬한 3,248쌍에서 표준오차 비율(S상결장/횡행결장)의 중앙값과, 각 표준오차를 해당 조직의 `sdY`로 나눈 뒤의 비율 중앙값을 출력합니다. 효과와 표준오차를 사용한 모형에 표본 수를 별도로 대입하지 않습니다.

[Giambartolomei 등(2014) 그림 1](https://doi.org/10.1371/journal.pgen.1004383.g001)의 단일 원인 변이 가정과 [coloc 5.2.3의 계산식](https://github.com/chr1swallace/coloc/blob/v5.2.3/R/claudia.R#L89-L115)을 사용합니다. 각 변이의 근사 베이즈 인자(ABF)를 형질별 구간 합계로 나눈 비중을 각각 `gᵢ`(대장암, `gwas_abf_share`), `eᵢ`(발현, `eqtl_abf_share`)로 둡니다. 분모에는 공통 변이 3,248개를 모두 포함합니다. `Q = Σ gᵢ eᵢ`(`sum_products`)는 같은 위치에 모인 근거를 나타냅니다. 이 값 자체를 공유 확률로 해석할 수 없습니다.

- 공유를 가정한 각 변이의 비중은 `gᵢ eᵢ / Q`입니다. R에서 모든 변이에 대해 `SNP.PP.H4`와 대조합니다.
- 공유 가설과 서로 다른 변이 가설의 사후확률 비는 `PP.H4 / PP.H3 = p12 / (p1 × p2) × Q / (1 − Q)`입니다. Python에서 두 조직과 세 설정 모두에 대해 기존 결과와 대조합니다.

[Python 검사](../tests/test_tissue_signals.py)는 [입력 체크섬](../results/coloc/20260923_094957_real/input_sha256.tsv)을 확인하고, 정렬 자료로 대표 변이·순위·사후확률을 독립적으로 계산합니다. 사후확률은 절대 오차 10⁻¹⁰ 이내에서 비교합니다. [해석과 한계](../reports/tissue_signals.md)를 함께 확인하세요.

### LINC02044 변이 간 상관

Python 3.11 이상과 curl을 사용합니다. [계산 코드](../scripts/audit_linc02044_ld.py)는 [두 조직의 비교표](../results/followup/linc02044_precision.tsv)와 공개 원본을 대조해 [세 쌍의 집단별 상관](../results/followup/linc02044_ld.tsv), [개인별 상관의 재표집 범위](../results/followup/linc02044_ld_bootstrap.tsv), [S상결장 제외 변이 대조표](../results/followup/linc02044_sigmoid_ld.tsv)를 만듭니다. `online`은 없는 자료를 받고 `cached`는 로컬 자료만 읽습니다. 단위 테스트는 원본을 받지 않고 실행할 수 있습니다.

```powershell
py -B scripts/audit_linc02044_ld.py --source online
py -B scripts/audit_linc02044_ld.py --source cached
py -B -m unittest discover -s tests -p 'test_linc02044_ld.py'
```

2026-12-26에 [GCST90129505](https://www.ebi.ac.uk/gwas/studies/GCST90129505)의 GRCh38 chr3:112685041–113685041을 조회했습니다. 헤더를 제외하고 각 행에 LF를 붙인 7,893행의 SHA-256은 `2a6e873b605cc3084fb1bf41384c8ae0648c18b486416d4114c0eda2784b047c`입니다. 아래 [GWAS 색인](#누락된-gwas-변이와-공통-입력의-순위-확인)과 같은 버전입니다. 공통 입력에서 선택한 세 행은 모두 `hm_code=10`이며, 제출된 `Variant_id`에서 GRCh37 위치를 읽고 두 조직의 GRCh38 키와 효과 대립유전자 G를 확인합니다.

| 변이 | GRCh38 위치 | GRCh37 위치 | 참조 / 대체 염기 |
| --- | ---: | ---: | --- |
| rs13086367 | 113185041 | 112903888 | A / G |
| rs2613946 | 113106726 | 112825573 | A / G |
| rs2399434 | 113014633 | 112733480 | A / G |

[1000 Genomes Phase 3 동결본](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/)의 `ALL.chr3.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz`에서 아래 제외 변이까지 포함한 네 위치는 rsID가 비어 있어 좌표와 염기쌍으로 대조했습니다. 첫 바이트는 0이고 양 끝을 포함합니다. 색인은 범위 선정에만 사용했고, 재실행할 때는 아래 두 압축 구간의 길이와 해시를 검증합니다. 전체 염색체 파일의 해시는 확인하지 않았습니다.

| 자료 | 바이트 범위 | SHA-256 |
| --- | --- | --- |
| VCF 색인(.tbi) | 전체 | `e993b87848124792f6d5bf53f8e0646bfe10861d82e32f34b179d2af12339682` |
| VCF 헤더 | 0–9163 | `8d9df51d2cc3cf802de54a18186d1199bba657f8fb53f7ca2e5d0e1a5e163439` |
| VCF 구간 | 604490808–605905540 | `fb3554aade2d3fa7047438638dad89538923bc9944d2cbb30151f7e4c7cc1e73` |

[LMOD1과 같은 표본 목록](#lmod1-참조-표본의-빈도와-상관-상한)으로 헤더의 2,504명과 순서를 대조합니다. 각 위치에서 한 행만 일치해야 하며 `PASS`, 결측 없는 위상 결정 유전형, 전체 대립유전자 수와 집단별 빈도를 확인합니다. 캐시는 `data/raw/summary_statistics/` 아래 `peak_validation`(GWAS), `phase3_lmod1`(표본 목록), `phase3_linc02044`(3번 염색체)에 둡니다.

`n_AA`부터 `n_GG`까지는 `rsid1`, `rsid2` 순서로 두 염기를 읽어 센 염색체 수입니다. [상관 계산](https://www.cog-genomics.org/plink/2.0/ld)에서 `haplotype_r`은 염색체별 G 유무(0 또는 1), `dosage_r`은 개인별 G 개수(0, 1, 2)의 피어슨 상관계수입니다. 각 `r2`는 반올림 전 상관계수의 제곱입니다. [검사 코드](../tests/test_linc02044_ld.py)는 조합별 개수에서 염색체 단위 상관을 다시 계산하고, 한쪽 염기 기준을 바꾸면 상관계수의 부호가 반전되는지 확인합니다.

### 개인별 유전형 상관의 재표집

2026-12-29에 [위 명령](#linc02044-변이-간-상관)으로 같은 GRCh37 위치·염기쌍과 Phase 3 v5b의 표본 순서·체크섬을 재확인했습니다. 드문 염기의 수는 각 위치에서 A와 G의 관측 수 중 작은 값입니다. [기존 집계표](../results/followup/linc02044_ld.tsv)에서 첫 위치의 G 개수는 `n_GA + n_GG`, 둘째 위치는 `n_AG + n_GG`이고, A 개수는 각각 전체 염색체 수에서 G 개수를 뺀 값입니다.

표본 목록의 `pop`별로 [층화 부트스트랩](https://stat.ethz.ch/R-manual/R-devel/library/boot/html/boot.html)을 적용했습니다. 한 사람의 세 위치별 G 개수를 한 묶음으로 복원 추출합니다. 아래 순서로 각 세부 집단에서 원래 인원수만큼 뽑아 합친 뒤 유럽계와 동아시아계에서 따로 상관을 계산합니다. 세부 집단 안에서는 VCF의 표본 순서를 사용합니다.

| 참조 표본 | 세부 집단과 인원수 | Python 난수 시드 |
| --- | --- | ---: |
| EUR | CEU 99, FIN 99, GBR 91, IBS 107, TSI 107 | 20261229 |
| EAS | CDX 93, CHB 103, CHS 105, JPT 104, KHV 99 | 20261230 |

Python 3.14.6의 `random.Random(seed).choices`로 표본별 10,000회 반복했습니다. [결과표](../results/followup/linc02044_ld_bootstrap.tsv)의 `dosage_r`은 개인별 G 개수의 부호 있는 상관입니다. `delta_r2`는 같은 추출에서 반올림 전 r²(rsid1, rsid2)에서 r²(rsid1, rsid3)를 뺀 값입니다. 한 위치라도 분산이 0이면 계산을 중단합니다.

`estimate`는 원래 참조 표본에서 구한 값입니다. `p025`와 `p975`는 재표집 결과의 2.5, 97.5 백분위수로, [선형 보간](https://docs.python.org/3.14/library/statistics.html#statistics.quantiles)에 `statistics.quantiles(n=40, method='inclusive')`를 사용했습니다. 세 변이와 표본 구성을 고정한 [기술적 비교](../reports/tissue_signals.md#참조-표본을-다시-뽑아도-상관의-차이가-유지되는가)이며 여러 비교에 대해 동시 보정한 구간은 아닙니다.

### S상결장 G/C 변이의 참조 표본 대조

위의 `audit_linc02044_ld.py`는 [GTEx 신호 대조표](../results/followup/linc02044_signals.tsv)에서 S상결장 `rank=1`인 `rs2613961`의 제외 사유와 남은 발현 1위 `rs2613946`을 확인합니다. 같은 GWAS 구간과 1000 Genomes Phase 3 염색체 3번 압축 블록을 사용합니다. [집계표](../results/followup/linc02044_sigmoid_ld.tsv)는 이 두 변이만 따로 담습니다.

| 변이 순서 | GRCh38 위치 | 제출 GRCh37 위치 | VCF REF / ALT | GWAS hm_code |
| --- | ---: | ---: | --- | ---: |
| 1. rs2613961 | 113110314 | 112829161 | G / C | 5 |
| 2. rs2613946 | 113106726 | 112825573 | A / G | 10 |

`n_GA`, `n_GG`, `n_CA`, `n_CG`는 위 순서로 같은 염색체에서 읽은 두 염기의 조합 수입니다. `n_GG`와 `n_CA`의 합은 두 위치 중 한쪽에만 대체 염기가 있는 염색체 수입니다. 첫 위치에서는 C, 둘째 위치에서는 G를 세어 염색체별 유무와 개인별 개수의 상관계수를 각각 제곱합니다. G/C의 연구 표본 내 가닥 방향을 확정할 수 없어 부호 있는 효과의 정렬에는 쓰지 않습니다.

2026-12-27에 아래 세 원본을 추가 대조했습니다. [GWAS 정렬 로그](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90129001-GCST90130000/GCST90129505/harmonised/GCST90129505.running.log) 12–16행의 실행 버전은 0.1.0(2024-09-22)입니다. 46–50행과 61·65행에 따르면 코드 5는 전체 위치의 10%에서 확인한 우세 방향을 바탕으로 정방향을 가정했고 코드 10은 정방향에서 염기 순서가 일치했습니다. 이 기록은 개별 변이의 대치 품질을 알려주지 않습니다. dbSNP 157에서는 `placements_with_allele`의 `NC_000003.11`과 `NC_000003.12`를 사용해 SPDI 위치에 1을 더했습니다. 두 rsID에 다른 대체 염기도 등록돼 있어 위 염기쌍까지 확인했습니다.

| 추가 대조 자료 | SHA-256 |
| --- | --- |
| GCST90129505.running.log | `bc967783e651e1d03b01565c1e2ebc4bb1b5c4b3adfe01028a2304664497bbc0` |
| [RefSNP rs2613961](https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/2613961) | `2c6f70fce6dcbb7aca4bc13c255f6078be6e4b13a67b9049451b9aa56391f8d1` |
| [RefSNP rs2613946](https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/2613946) | `981529fb474c5d1b567cce5339209904ec75a6bb406171fb9d8e7aa384cfc563` |

### GTEx v8의 조건부 발현 신호 대조

[대조 코드](../scripts/audit_linc02044_signals.py)는 Python 3.11 이상과 curl을 사용합니다. `online`은 없는 자료를 내려받고 `cached`는 기존 캐시만 읽습니다. 두 모드 모두 아래 SHA-256을 확인합니다. 캐시는 Git에서 제외한 `data/raw/summary_statistics/gtex_independent/`에 보관합니다.

```powershell
py -B scripts/audit_linc02044_signals.py --source online
py -B scripts/audit_linc02044_signals.py --source cached
py -B -m unittest discover -s tests -p 'test_linc02044_signals.py'
```

| 2026-12-26에 확인한 GTEx v8 자료 | SHA-256 |
| --- | --- |
| [GTEx_Analysis_v8_eQTL_independent.tar](https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL_independent.tar) | `6b2e530f0420eda169cf52753dbd079a7239a92ea9c9dac64d35451ab0bd9a88` |
| [LINC02044 공개 LD 응답](https://gtexportal.org/api/v2/dataset/ld?gencodeId=ENSG00000243795.1&datasetId=gtex_v8&itemsPerPage=100000) | `f65565361a52a08f0a4131ae01d6055135a101fc296baedc1223e48056b76a1a` |

[GTEx v8 논문 그림 2B와 본문](https://doi.org/10.1126/science.aaz1776)의 단계적 회귀 결과 중 `ENSG00000243795.1`을 조회합니다. 원본의 `Colon_Sigmoid.v8.independent_eqtls.txt.gz` 2,681–2,682행과 `Colon_Transverse.v8.independent_eqtls.txt.gz` 3,063–3,064행입니다. 모든 행 번호는 헤더를 제외하고 1부터 셉니다. [네 행의 대조표](../results/followup/linc02044_signals.tsv)에서 `gtex_`로 시작하는 순위·변이 수·기울기·표준오차·명목 p값은 이 원본의 값입니다.

[기준선 체크섬](../results/coloc/20260923_094957_real/input_sha256.tsv)으로 수집 GWAS·eQTL, 정제 제외표, 공통 입력을 검증합니다. 조직과 GRCh38 위치·염기 순서·rsID를 대조합니다. `gwas_row`와 `eqtl_row`는 수집 자료의 행 번호입니다. 두 자료에서 모두 `palindromic_snp`로 제외된 경우 공통 입력 순위는 `NA`입니다. `shared_eqtl_rank`는 조직별 공통 입력 3,248개에서 해당 변이보다 작은 발현 p값 개수에 1을 더한 값입니다.

공개 LD 자료의 768개 변이 중 557개가 공통 입력과 일치합니다. 방향을 바꾼 중복 쌍과 자기 자신과의 쌍을 허용하지 않고, 46,992쌍 중 양쪽 변이 ID가 모두 일치한 28,284쌍을 셉니다. `gtex_r2_to_lead`는 [GTEx 시각화의 r² 표기](https://github.com/broadinstitute/gtex-viz/blob/f9d18299b2bcb69e4a919a4afa359c99a33fbc3b/src/GeneEqtlVisualizer.js#L855)에 따라 각 변이와 공통 입력의 발현 1위 변이를 비교합니다. 두 변이가 같거나 쌍이 반환되지 않으면 `NA`로 기록합니다. [해석 범위](../reports/tissue_signals.md#gtex가-구분한-발현-신호)를 참고하세요.

### 발현 신호별 공개 상관 자료 검증

위 [GTEx v8 대조 명령](#gtex-v8의-조건부-발현-신호-대조)은 [발현 신호 네 행](../results/followup/linc02044_signals.tsv)과 [상관 자료 범위 표](../results/followup/linc02044_gtex_ld_coverage.tsv)를 함께 생성합니다. 2027-01-02에 단계적 회귀 원본과 공개 상관 응답을 새로 받아 위 두 SHA-256과 대조했습니다. 전체 46,992쌍의 r² 범위는 0.100021–1이었습니다. 이 최솟값으로 수록 기준이나 빠진 쌍의 상관을 추정하지 않았습니다.

각 조직의 `rank1_rsid`, `rank2_rsid`는 단계적 회귀에서 찾은 두 변이입니다. `between_r2`는 이 쌍의 공개 r²이며 미수록이면 `NA`입니다. GRCh38 위치와 염기를 포함하는 GTEx 변이 ID로 쌍의 순서에 관계없이 대조합니다.

- 신호 변이 자체가 입력에 있으면 `rank1_self` 또는 `rank2_self`에만 집계합니다. 정제에서 제외된 S상결장 첫 신호는 `rank1_self`의 개수가 0입니다.
- 나머지 변이는 두 신호 각각과의 쌍이 수록됐는지에 따라 `rank1_only`, `rank2_only`, `both`, `neither`로 나눕니다. 보고된 값의 크기에 따라 변이를 거르지 않습니다.
- `eqtl_abf_share`, `gwas_abf_share`, `share_given_h4`는 각각 발현, 대장암, 원인 변이 공유 가정 아래의 [변이별 근거](#세-유전자의-조직별-공위치-비교)를 범주별로 합한 값입니다. 각 열의 분모에는 해당 조직의 3,248개 전체가 들어갑니다. 이 비중은 공위치 확률(PP.H4)과 구분합니다.

R `coloc 5.2.3` 기본 설정으로 두 조직을 각각 다시 적합했습니다. 공개 쌍의 양쪽 열에서 신호별 변이 목록을 따로 추출해 12개 범주의 개수를 대조했습니다. 가중치 합 36개가 Python 집계와 상대 오차 10⁻⁹ 이내에서 일치했습니다. [관찰 결과와 한계](../reports/tissue_signals.md#두-발현-신호와의-상관-자료-범위)

### S상결장 두 번째 발현 신호의 대조

[분석 코드](../scripts/audit_linc02044_secondary.py)는 위 [GTEx v8 원본 두 파일](#gtex-v8의-조건부-발현-신호-대조)과 [GWAS 구간·1000 Genomes Phase 3 v5b 자료](#linc02044-변이-간-상관)를 사용합니다. 2026-12-30에 원본을 다시 내려받아 위 체크섬과 대조했고, 캐시만으로도 [8행 집계표](../results/followup/linc02044_secondary_ld.tsv)가 동일하게 생성됐습니다. 저장소의 `linc02044_precision.tsv`와 `linc02044_signals.tsv`를 사용하며 재생성할 때는 각각 위 R 비교와 GTEx 대조를 먼저 실행합니다.

```powershell
py -B scripts/audit_linc02044_secondary.py --source online
py -B scripts/audit_linc02044_secondary.py --source cached
py -B -m unittest discover -s tests -p 'test_linc02044_ld.py'
py -B -m unittest discover -s tests -p 'test_tissue_signals.py'
```

- `rs2293560`은 S상결장 단계적 회귀 2,682행의 `chr3_113019471_C_T_b38`입니다. [GWAS 구간 자료](../data/processed/acquisition/gwas.regional.tsv.gz) 43,362행과 [발현 구간 자료](../data/processed/acquisition/eqtl.regional.tsv.gz)의 S상결장 35,167행·횡행결장 381,677행에서 T 기준 효과를 확인했습니다. 제출 식별자는 `3:112738318_C/T`(GRCh37), 정렬 코드는 10입니다. 다른 네 위치도 같은 기준으로 좌표와 염기를 대조하되 [G/C 변이](#s상결장-gc-변이의-참조-표본-대조)의 연구 표본 내 가닥은 미확인입니다.
- `n_00`부터 `n_11`까지는 같은 염색체에서 두 위치를 순서대로 읽은 수입니다. 1은 해당 위치의 대체 염기(`alt1`, `alt2`), 0은 참조 염기입니다. 첫 위치에 대체 염기가 있을 때 둘째에도 있는 비율은 `n_11 / (n_10 + n_11)`, 반대 방향은 `n_11 / (n_01 + n_11)`입니다. `haplotype_r`은 염색체별, `dosage_r`은 개인별 상관입니다. G/C가 포함된 쌍은 두 상관의 제곱만 보고합니다.
- `gtex_gene_r2`는 두 집단에 같은 GTEx 공개 값을 표시합니다. 응답의 `data`에서 1부터 센 22,629번째 쌍은 `chr3_113014633_A_G_b38`과 `chr3_113019471_C_T_b38`이며 값은 0.663576입니다. 나머지 비교 쌍은 응답에 없어 `NA`로 표시했습니다. [해석과 한계](../reports/tissue_signals.md#s상결장의-두-번째-신호는-어느-변이와-함께-나타나는가)

### LINC02044 조직별 빈도와 상관 상한

[빈도 대조 코드](../scripts/audit_linc02044_frequencies.py)는 [앞서 대조한 다섯 변이](#s상결장-두-번째-발현-신호의-대조)에서 GTEx v8의 두 조직과 1000 Genomes Phase 3 v5b의 유럽계·동아시아계 표본을 비교합니다. `online`은 누락된 참조 파일을 받고 `cached`는 로컬 자료만 읽습니다. [단위 테스트](../tests/test_linc02044_frequencies.py)는 내려받기 없이 실행됩니다.

```powershell
py -B scripts/audit_linc02044_frequencies.py --source online
py -B scripts/audit_linc02044_frequencies.py --source cached
py -B -m unittest discover -s tests -p 'test_linc02044_frequencies.py'
```

[입력 체크섬](../results/coloc/20260923_094957_real/input_sha256.tsv)으로 발현 구간 표와 조직별 표본 수 파일을 검증합니다. [빈도표](../results/followup/linc02044_frequencies.tsv)의 `eqtl_row`는 `eqtl.regional.tsv.gz`에서 헤더를 제외하고 1부터 센 행입니다. GRCh38 좌표·rsID·염기쌍을 대조하고, 각 위치의 `an`이 조직별 표본 수의 두 배인지 확인합니다. [GTEx 단계적 회귀](#gtex-v8의-조건부-발현-신호-대조)에 실린 네 행에서는 `maf`도 교차 검증합니다. G/C 변이 `rs2613961`은 빈도만 대조하며 공위치 입력에는 계속 제외합니다.

2026-12-31에 [EBI의 GTEx v8 재배포 자료](https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/)에서 GRCh38 3번 염색체 112685041–113685041 구간을 다시 받아 열 개 행의 `maf`와 `an`을 대조했습니다. 아래는 `audit_lmod1_coverage.source_rows`가 반환한 구간 전체의 해시입니다. 헤더를 빼고 각 행 끝에 LF를 붙였으며, 색인 해시는 압축된 `.tbi` 파일 기준입니다.

| 파일 | 구간 행 수 | 구간 SHA-256 | 색인 SHA-256 |
| --- | ---: | --- | --- |
| Colon_Sigmoid.tsv.gz | 112,058 | `c7819d402260f7e2b3b1a9897ff466aa34a9be209f31f62effea8ab2a966d4d3` | `d657eaf121e28dda8f300ae6365194b70640de7b2bfefe77a3ff717339510c7d` |
| Colon_Transverse.tsv.gz | 127,010 | `483127008ca1f8871e0679b157ba98a827c842511928c717e8600961ce316f85` | `85879c81902e77a52afaf1b01cc08d29044ffca2995bc84cdea726ec634ef54f` |

GTEx는 보고된 소수 대립유전자 빈도(`maf`)를 그대로 사용합니다. 이 값으로 효과 염기의 빈도나 실제 관측 횟수를 추정하지 않습니다. 참조 표본은 [검증한 유전형](#linc02044-변이-간-상관)에서 두 염기 중 적게 관찰된 쪽을 세고, 그 빈도와 GTEx 빈도의 절대 차이에 100을 곱해 `*_gap_pp`(퍼센트포인트)를 계산합니다.

두 위치가 같은 염색체 집합에서 관찰됐다고 가정합니다. 소수 대립유전자 빈도를 작은 순서로 `p ≤ q ≤ 0.5`라 두면 [염색체별 r² 상한](../results/followup/linc02044_r2_bounds.tsv)은 `p(1−q) / [q(1−p)]`입니다. [VanLiere와 Rosenberg(2008) 식 2~5와 표 1](https://doi.org/10.1016/j.tpb.2008.05.006)에 따라 두 염기가 동시에 나타날 수 있는 빈도의 양 끝에서 r²를 계산해 큰 값을 택합니다. 한쪽 염기 기준을 바꿔도 r²는 같습니다. 인원수만 같다고 두 위치의 실제 관측 대상까지 같다고 보장할 수는 없습니다. [결과와 적용 범위](../reports/tissue_signals.md#두-조직의-빈도에서-가능한-상관의-범위)

### LINC02044 공통 변이의 참조 집단별 범위

[대조 코드](../scripts/audit_linc02044_coverage.py)는 Python 3.11 이상과 curl을 사용합니다. `online`은 없는 자료를 내려받고 `cached`는 캐시만 사용합니다. 두 명령 모두 [범주별 집계표](../results/followup/linc02044_coverage.tsv)만 씁니다. [단위 테스트](../tests/test_linc02044_coverage.py)는 다운로드 없이 실행합니다.

```powershell
py -B scripts/audit_linc02044_coverage.py --source online
py -B scripts/audit_linc02044_coverage.py --source cached
py -B -m unittest discover -s tests -p 'test_linc02044_coverage.py'
```

2026-12-29에 [위와 같은 GWAS 구간·1000 Genomes Phase 3 v5b 헤더·색인·표본 목록](#linc02044-변이-간-상관)을 확인했습니다. 3번 염색체 VCF에서 사용한 압축 구간은 602542840–608454182바이트(0부터, 양 끝 포함)이며 SHA-256은 `c8bceafae21f459b214ce1174ffa291c17edd3cc5fcb9013a3486ad87102cb9c`입니다. 캐시는 `data/raw/summary_statistics/phase3_linc02044/ld_coverage.bgz`입니다. 완전한 행이 가장 바깥의 두 대상 위치(GRCh37 112404411–113403218)를 양쪽에서 둘러싸는지 확인합니다.

[기준선의 정렬 입력](../results/coloc/20260923_094957_real/input_sha256.tsv) 해시와 두 조직의 변이 순서·GWAS 통계를 검증합니다. GRCh38 키로 GWAS 원본을 찾고 제출 식별자 `Variant_id`에서 GRCh37 위치를 읽습니다. [GWAS Catalog 정렬 코드](https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics/)가 10인 3,243개와 11인 5개는 제출 식별자의 염기 순서가 서로 반대입니다. 코드 11은 이미 정렬된 효과값을 그대로 사용합니다. 5개 중 `rs12490723`은 두 표본에서 모두 다형성이었고, 4개는 참조 위치가 없었습니다.

- `both`, `EUR_only`, `EAS_only`, `neither`는 참조 염기와 대체 염기가 각각 정렬 입력의 다른 염기와 효과 염기에 일치하는 이대립유전자 변이를 분류합니다. 표본 순서·필터·유전형·대립유전자 수·빈도를 검증한 뒤 개인별 대체 염기 개수가 달라지는 집단을 표시합니다. 모든 사람이 이형접합인 예외는 단형으로 세지 않고 검사를 중단합니다.
- `position_absent`는 해당 위치에 행이 없는 경우입니다. 여러 대체 염기 중 목표 염기쌍을 그대로 찾으면 `multi_exact`, 공통 접미 염기를 제외해야 보이면 `multi_padded`입니다. 후자는 `rs141869152`의 TG→CG와 `rs4082467`의 AAGAG→GAGAG입니다. 이 행들을 분할해 유전형을 추정하지 않았습니다. 나머지 염기 불일치(`allele_mismatch`)는 0건이었습니다.
- 각 `*_abf_share`는 [기존 모형의 형질별 근사 베이즈 인자](#세-유전자의-조직별-공위치-비교)를 3,248개 전체 합계로 나누고 범주별로 합한 값입니다. `*_share_given_h4`는 원인 변이를 공유한다고 가정했을 때 해당 범주에 배정된 비중(두 형질의 인자 곱을 전체 곱의 합으로 나눠 합산)입니다. 각 열의 합은 반올림 오차 내에서 1입니다.

두 조직의 기본 설정(`p12=1e-5`)에서 전체 입력으로 R `coloc 5.2.3`을 다시 실행했습니다. H0–H4 사후확률 10개는 기존 값과 절대 오차 10⁻¹⁰ 이내, 7개 범주의 비중 35개는 Python 집계와 상대 오차 10⁻⁹ 이내에서 일치했습니다. [해석과 한계](../reports/tissue_signals.md#공통-변이의-참조-집단별-범위)를 함께 확인하세요.

### LINC02044 공통 변이의 빈도 비교

[구간 빈도 비교 코드](../scripts/audit_linc02044_regional_maf.py)는 위의 [참조 범위 검증](#linc02044-공통-변이의-참조-집단별-범위)을 재사용합니다. `online`은 없는 참조 파일을 받습니다. `cached`는 로컬 캐시만 읽습니다. 두 명령은 같은 [조직별 집계표](../results/followup/linc02044_regional_maf.tsv)를 생성합니다.

```powershell
py -B scripts/audit_linc02044_regional_maf.py --source online
py -B scripts/audit_linc02044_regional_maf.py --source cached
py -B -m unittest discover -s tests -p 'test_linc02044_*.py'
```

2027-01-02에 [GTEx v8 재배포 구간](#linc02044-조직별-빈도와-상관-상한)을 다시 받아 두 조직의 구간 및 색인 해시가 위 기록과 일치하는지 확인했습니다. 정렬 입력의 `eqtl_source_row`로 원래 발현 행을 찾고 조직·GRCh38 좌표·염기·변이 ID를 대조합니다. 조직마다 3,248개 모두에서 원본과 저장된 `maf`, `an`이 일치했습니다.

- `all`은 전체 입력입니다. `full_an`과 `reduced_an`은 집계한 대립유전자 수가 각각 조직별 표본 수의 두 배와 같거나 작은 경우입니다. 두 조직 모두 0보다 크고 표본 수의 두 배 이하인 짝수만 허용합니다.
- 정확히 일치하는 이대립유전자 변이에서 참조 빈도는 두 염기 중 적은 쪽의 개수를 집계 수로 나눈 값입니다. 한 종류만 관찰되면 0입니다. GTEx가 보고한 소수 대립유전자 빈도와의 절대 차이에 100을 곱해 퍼센트포인트로 나타냅니다. `both`는 두 표본에서 모두 다형인 변이만 비교하는 별도 집계입니다.
- `EUR_closer`, `EAS_closer`, `tie`는 반올림 전 두 차이의 대소로 구분합니다. `unavailable`은 대응할 참조 빈도가 없는 행입니다. 각 행에서 중앙값은 비교 가능한 `n_compared`개만 사용합니다. 분류는 보고된 빈도에 따른 기술 통계이며 표본 오차를 반영한 검정은 수행하지 않았습니다.
- `gwas_abf_share`, `eqtl_abf_share`, `share_given_h4`는 각각 대장암, 해당 조직 발현, 원인 변이 공유 가정 아래의 [기존 가중치](#linc02044-공통-변이의-참조-집단별-범위)를 합한 값입니다. 분모는 비교 불가 변이까지 포함한 3,248개 전체입니다. 집계 수별 두 행과 빈도 비교별 네 행은 각각 전체를 나누므로 두 분류를 합산하지 않습니다.

두 조직의 전체 입력으로 R `coloc 5.2.3`의 기본 설정을 다시 계산했습니다. 조직당 8개 행의 표본 집계와 빈도 차이 중앙값을 대조했고, 가중치 합 48개가 Python 결과와 상대 오차 10⁻⁹ 이내에서 일치했습니다. [결과와 한계](../reports/tissue_signals.md#공통-변이-전체의-조직별-빈도-비교)

## 누락된 GWAS 변이와 공통 입력의 순위 확인

Python 3.11 이상에서 첫 명령만 실행하면 저장소 안의 자료로 [11개 조합의 검증표](../results/followup/candidate_peak_qc.tsv)를 다시 만듭니다. [검증 코드](../scripts/audit_candidate_peaks.py)는 조합별 검토표와 [기존 누락 감사](../results/final/missing_peak_audit.tsv)를 구간·버전 포함 유전자 ID·조직으로 연결합니다. `missing_trait=eqtl`은 GWAS 변이가 eQTL 쪽에 없는 경우입니다. `regional_row`는 [수집 GWAS 표](../data/processed/acquisition/gwas.regional.tsv.gz)에서 헤더를 제외하고 1부터 센 행 번호입니다. 순위는 [정제 GWAS](../data/processed/harmonization/gwas.cleaned.tsv.gz)와 [공통 입력](../data/processed/harmonization/shared.aligned.tsv.gz)으로 계산합니다.

```powershell
py scripts/audit_candidate_peaks.py
py scripts/audit_candidate_peaks.py --source online
py scripts/audit_candidate_peaks.py --source cached
```

두 번째 명령은 [공개 원본](DATA_ACQUISITION.md)의 해당 위치와 대조 변이를 색인으로 확인합니다. Windows의 `curl.exe`로 필요한 범위만 받아 `data/raw/summary_statistics/peak_validation/`에 저장하고 기존 캐시는 재사용합니다. 세 번째 명령은 이 캐시로만 같은 검사를 반복합니다. 세 명령은 같은 표를 생성하며 공위치 모형을 다시 추정하지 않습니다.

[2026-12-19 대조](../reports/candidate_peak_qc.md)에 사용한 Tabix 색인의 SHA-256은 아래와 같습니다. 전체 요약통계 파일의 체크섬은 검증하지 않았습니다.

| 자료 | 색인 SHA-256 |
| --- | --- |
| GCST90129505.h | `a4d053d459fefe96ccc54a1705b214bdf03953a4b61134f5b73241bfdea553aa` |
| GTEx v8 Colon_Sigmoid | `d657eaf121e28dda8f300ae6365194b70640de7b2bfefe77a3ff717339510c7d` |
| GTEx v8 Colon_Transverse | `85879c81902e77a52afaf1b01cc08d29044ffca2995bc84cdea726ec634ef54f` |

### LMOD1 구간 전체에서 누락 단계 확인

[LMOD1 검증 코드](../scripts/audit_lmod1_coverage.py)는 같은 색인과 캐시를 사용합니다. 첫 명령은 필요한 구간을 내려받거나 캐시를 재사용합니다. 두 번째는 네트워크 없이 같은 구간을 재검증하며 캐시가 부족하면 중단합니다.

```powershell
py scripts/audit_lmod1_coverage.py --source online
py scripts/audit_lmod1_coverage.py --source cached
```

두 명령은 각각 정제 GWAS 6,467개 전체의 분류별 개수를 출력합니다. [상세 표](../results/followup/lmod1_coverage.tsv)는 H4 대표 변이까지의 1~28위와 위치가 같아도 대립유전자 쌍이 달랐던 4,162위를 담습니다. `eqtl_position_rows`, `eqtl_allele_rows`, `eqtl_gene_rows`는 각각 같은 위치, 같은 대립유전자 쌍, 같은 쌍과 LMOD1이 확인된 원본 행 수입니다. GTEx 원본의 유전자 ID는 버전 접미사를 제외해 연결하고 저장소 내부에서는 버전·구간·조직을 모두 대조합니다.

2026-12-21에 확인한 GRCh38 chr1:201,416,318–202,416,318의 SHA-256입니다. 헤더를 제외한 색인 조회 결과를 원래 순서대로 각 행 끝에 LF를 붙여 UTF-8로 계산했습니다.

| 자료 | 조회 행 수 | 구간 SHA-256 |
| --- | ---: | --- |
| GCST90129505.h | 7,477 | `ef1f281e811e4beab68e637f2bfe55dd4307c1417468f1b93591f284c457c858` |
| GTEx v8 Colon_Sigmoid | 148,654 | `006b6d27724a45302019b9eaf4828b99e7451d3e15a02b42fea9678988d1bc10` |

별도로 [GWAS Catalog 제출 파일 목록](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90129001-GCST90130000/GCST90129505/)에서 `GCST90129505_buildGRCh37.tsv`의 첫 65,536바이트만 받아 헤더 9개 열을 확인했습니다. GRCh37의 좌표나 통계량을 GRCh38 분석에 합치지 않았습니다.

### LMOD1 참조 표본의 빈도와 상관 상한

Python 3.11 이상과 curl을 사용합니다. [검증 코드](../scripts/audit_lmod1_reference.py)는 위의 GWAS 원본 구간 캐시와 [LMOD1 순위표](../results/followup/lmod1_coverage.tsv)를 사용합니다. `online`은 없는 자료를 받고 `cached`는 로컬 자료로만 실행합니다. 두 명령은 [집단별 집계표](../results/followup/lmod1_reference.tsv)만 갱신합니다.

```powershell
py -B scripts/audit_lmod1_reference.py --source online
py -B scripts/audit_lmod1_reference.py --source cached
py -B -m unittest discover -s tests -p 'test_lmod1_reference.py'
```

2026-12-23에 [1000 Genomes Phase 3, 20130502 동결본](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/)에서 `integrated_call_samples_v3.20130502.ALL.panel`과 `ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz`의 일부를 확인했습니다. 아래 범위는 원본 파일의 첫 바이트가 0이고 양 끝을 포함합니다.

| 자료 | 바이트 범위 | SHA-256 |
| --- | --- | --- |
| 표본 목록 | 전체 | `b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858` |
| VCF 첫 압축 블록 | 0–11328 | `2a15b0fef8de45931b0a7f0728f3dd3372379a9763b76c43089357db72725b1a` |
| VCF 구간 | 900867915–906239570 | `fd46669687f1883deb5500de098cea2ada0bc19b89c996c2613dc9d757048efb` |
| 범위 선정에 사용한 VCF 색인(.tbi) | 전체 | `b7ebe6ef55617b4d28d2f804669fcb4d0e045fd6bad547eac0553aefde2e1853` |

구간은 GWAS 제출 식별자 `Variant_id`에서 읽은 GRCh37 chr1:201,412,411–202,357,426을 양쪽 여유 구간과 함께 포함합니다. 색인의 선형 인덱스로 압축 블록 경계를 정해 재실행 시에는 고정한 범위와 해시를 사용합니다. 경계에 걸친 불완전한 행은 버립니다. 전체 염색체 파일의 해시는 검증하지 않았습니다.

표본 2,504명의 ID와 순서가 일치해야 합니다. 26개 위치에서 한 행씩 일치하고 대립유전자 쌍·필터·유전형 완전성을 확인한 뒤, 전체 대립유전자 수와 집단별 빈도를 VCF의 AC·AN·EUR_AF·EAS_AF와 대조합니다. 집단별 빈도의 반올림 허용 오차는 0.00005입니다. 원본과 표본 목록은 Git에서 제외한 `data/raw/summary_statistics/phase3_lmod1/`에만 저장합니다.

`pos`는 GRCh37 위치, `allele_count`와 `panel_eaf`는 참조 표본에서 센 GWAS 효과 대립유전자의 수와 빈도입니다. `max_r2_*`는 1~24위와 지정한 공통 변이 사이의 [빈도에 따른 상한](../reports/lmod1_reference.md)입니다. 한 위치가 단형인 쌍과 비교 기준 자체의 행(25·28위)은 `NA`입니다. 미수록·불일치가 있으면 중단합니다.

### LMOD1의 gnomAD 전장유전체 빈도

Python 3.11 이상과 curl로 [GRCh38 순위표](../results/followup/lmod1_coverage.tsv)에서 지정한 26개 변이를 검증합니다. [검증 코드](../scripts/audit_lmod1_gnomad.py)는 `online`에서 필요한 압축 구간만 받고 `cached`에서는 네트워크를 사용하지 않습니다. [결과표](../results/followup/lmod1_gnomad.tsv)의 SHA-256은 `3bfae9a2829fe775bcc02d398cb2cbec56f8b5ca47f2359653dde190ddcb9d40`입니다(LF).

```powershell
py -B scripts/audit_lmod1_gnomad.py --source online
py -B scripts/audit_lmod1_gnomad.py --source cached
py -B -m unittest discover -s tests -p 'test_lmod1_gnomad.py'
```

2026-12-23에 [gnomAD v4.1 genomes](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/)의 `gnomad.genomes.v4.1.sites.chr1.vcf.bgz`를 사용했습니다. [색인](https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr1.vcf.bgz.tbi)의 선형 인덱스로 각 위치를 찾고, 앞뒤에 온전한 행이 있는 압축 블록을 골랐습니다. 색인 전체 SHA-256은 `2db193d8be22bcc44ca4d362f972ddbd1ae2a2ff81641e78ea73df392cd8d474`입니다. 재실행 시 [구간별 바이트 범위와 SHA-256](../data/processed/acquisition/lmod1_gnomad_ranges.tsv)을 사용합니다. 범위는 0부터 시작하고 양 끝을 포함합니다. 검증한 26개 구간은 총 830,276바이트입니다. 전체 염색체 파일의 해시는 검증하지 않았습니다.

19·22·24·25위는 같은 위치와 rsID에 여러 행이 있습니다. 위치별 행 수(`rows_at_pos`)와 원래 대체 대립유전자 수(`n_alt_alleles`)를 구분합니다. 26개 모두 GWAS의 다른 대립유전자가 REF, 효과 대립유전자가 ALT인 행 하나가 일치하고 `FILTER=PASS`여야 합니다. 미수록·중복 일치·필터 탈락·분모 0은 검증을 중단합니다. `segdup`·`lcr` 표시는 별도로 보존합니다.

[두 집단](https://gnomad.broadinstitute.org/news/2023-11-genetic-ancestry/)별로 전장유전체의 `AC_nfe/AN_nfe`와 `AC_eas/AN_eas`를 계산해 각각 `AF_nfe`, `AF_eas`와 대조합니다(상대 허용 오차 0.000005). 분모가 양수인 행에서만 관측 수 0을 인정합니다. 엑솜 합산 빈도는 사용하지 않습니다. [결과 해석과 표본 중복](../reports/lmod1_reference.md#gnomad-전장유전체와-비교)을 함께 확인하세요.

### 원논문 보충표와 GWAS 변이 대조

Python 3.11 이상에서 [출판사 보충표](https://doi.org/10.1038/s41588-022-01222-9)를 저장소 밖에 받은 뒤 [검증 코드](../scripts/audit_gwas_supplement.py)를 실행합니다. 사용자 파일이 이미 있으면 아래 다운로드를 건너뜁니다.

```powershell
$book = "../41588_2022_1222_MOESM3_ESM.xlsx"
if (-not (Test-Path -LiteralPath $book)) {
    curl.exe -fSL "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01222-9/MediaObjects/41588_2022_1222_MOESM3_ESM.xlsx" -o $book
}
py scripts/audit_gwas_supplement.py $book --source online
py scripts/audit_gwas_supplement.py $book --source cached
```

2026-12-21에 확인한 XLSX의 SHA-256은 `8c01f6ace7542e30debbe37a69830a088c4d10e86bb18b06f2fd5cbaf37e8558`입니다. 파일과 위 GCST90129505.h 색인의 체크섬을 고정했습니다. `online`은 기존 캐시를 재사용하며 부족한 GWAS 범위만 요청합니다. `cached`는 같은 보충표와 로컬 캐시만 사용합니다.

[검증표](../results/followup/gwas_supplement.tsv)의 `missing`은 8개 구간의 1위와 LMOD1 1~24위의 합집합, `lead`는 구간 설정에 쓴 대조 변이입니다. GRCh38의 위치·대립유전자 쌍으로 공개 GWAS 행을 찾고 제출 식별자 `Variant_id`에서 GRCh37 위치를 읽습니다. `rsid_cells`는 ST1~ST21 셀 값에서 rsID 전체가 일치한 주소입니다. 누락 변이는 GRCh37 위치 숫자도 ST2 C5:C54, ST3 C6:C55, ST4 B4:C208에서 대조합니다. 쉼표를 제거하고 ST4의 C열에서는 위치를 추출합니다. 원본 표에 저장되지 않은 정밀도나 과거 rsID 별칭까지 복원하지 않습니다.

`st4_pos`는 B열에 저장된 값입니다. 대조 변이의 일치 여부는 C~G열의 제출 식별자·rsID·대립유전자·효과 방향으로 검증합니다. `eaf`는 공개 GWAS의 효과 대립유전자 빈도이고 `st3_raf_*`는 논문의 위험 대립유전자 빈도입니다. [좌표 차이와 해석 범위](../reports/candidate_peak_qc.md#원논문에서-확인한-변이별-품질)를 참고하세요.

## 실행 환경

모든 명령은 프로젝트 루트에서 실행합니다. 아래는 **Rscript가 PATH에 등록된 Windows PowerShell** 예시이며, Python 명령은 `py`를 사용합니다. RStudio에서도 환경 준비 후 `crc-gwas-eqtl.Rproj`를 열고 분석용 R 스크립트를 `source()`로 실행할 수 있습니다.

|구성|필요 조건|
|---|---|
|R 분석|R · `jsonlite`, `coloc`, `digest` · 기존 기록 환경은 R 4.6.1 / coloc 5.2.3|
|Python 보고·검증|Python 3.11 이상 · 기본 보고·자료 처리 스크립트는 표준 라이브러리 사용|
|한 장 요약 그림 생성|`matplotlib`, `numpy` · 맑은 고딕 등 생성 코드가 지원하는 한글 글꼴|
|원본 자료 재수집|네트워크와 `curl.exe` · 기존 결과 열람·정제 자료 재분석에는 불필요|

## 단계별 재분석

### 환경 준비

```powershell
Rscript --vanilla scripts/setup.R --coloc
Rscript --vanilla -e "source('R/bootstrap.R'); if (!requireNamespace('digest', quietly=TRUE)) install.packages('digest', lib=.libPaths()[1])"
```

`setup.R --coloc`는 `jsonlite`와 `coloc`를 준비하며, 두 번째 명령은 실제 자료 실행에 필요한 `digest`를 보완합니다. R 패키지는 프로젝트의 `.Rlib/`와 기존 라이브러리를 사용합니다. 버전은 `logs/package_versions.csv`와 실행별 `sessionInfo.txt`에 기록하지만 lockfile로 고정하지는 않습니다. 초기 설치에는 네트워크가 필요합니다.

Rscript가 PATH에 없다면 설치된 경로로 바꾸어 실행하세요. 예시는 `& 'C:\Program Files\R\R-4.6.1\bin\Rscript.exe' --vanilla scripts/setup.R --coloc`입니다.

### 저장된 자료로 초기 후보 탐색 재실행

```powershell
Rscript --vanilla run.R --offline
```

이 명령은 캐시를 읽는 `01_fetch_public.R`과 후보표를 만드는 `02_analyze_public.R`을 실행해 `results/public/`과 초기 보고서를 갱신합니다. 실제 공위치 분석이나 최종 보고서까지 실행하는 명령은 아닙니다. `--offline`을 빼면 없는 API 캐시만 내려받고 기존 캐시는 재사용합니다.

### 정제 구간 통계로 실제 공위치 분석 재실행

```powershell
Rscript --vanilla scripts/05_run_real_coloc.R
py scripts/report_real_coloc.py
```

저장소에 포함한 `data/processed/acquisition/`과 `data/processed/harmonization/`의 정제 자료를 사용합니다. 필요한 패키지가 있으면 추가 다운로드 없이 실행할 수 있습니다. 첫 명령은 `results/coloc/<실행시각>_real/`에 새 실행을 저장하고, 두 번째 명령은 posterior를 독립 검증한 뒤 공위치 보고서를 갱신합니다. 실행 위치는 `results/coloc/latest_real_run.txt`에 기록됩니다. 최종 후보표·최종 보고서는 이 명령으로 자동 갱신되지 않으며, 아래의 별도 실행 안내를 따릅니다.

기본 연구·조직·기준은 [config.R](../config.R)에 있습니다. 초기 유의 변이 중첩표인 `results/public/`은 공위치 분석 입력이 아닙니다. 별도 자료를 분석하려면 [입력 규격](DATA_DICTIONARY.md)과 [metadata 예제](../data/input/metadata.example.R)를 확인하고 `scripts/04_run_coloc.R`을 사용하세요.

### 한 장 연구 요약 그림 다시 만들기

```powershell
py -m pip install matplotlib numpy
py scripts/plot_research_overview.py
```

보존된 최종 후보표를 읽어 `reports/overview/research_overview.png`와 PDF를 갱신합니다. 공위치 분석을 새로 수행하는 명령은 아닙니다.

### 그 밖의 재현·검증

|작업|실행 안내|
|---|---|
|원본 구간 자료·발현 SD 재수집|[자료 확보](DATA_ACQUISITION.md)|
|QC·대립유전자 정렬 재생성|[기준 정렬](DATA_HARMONIZATION.md)|
|원본 누락 점검·최종 보고서 재생성|[최종 보고서 실행 순서](FINAL_REPORT.md)|
|R 입력·정렬 점검|`Rscript --vanilla tests/run_tests.R`|
|Python 단위 테스트|`py -m unittest discover -s tests -p 'test_*.py'`|

새로 복제한 저장소에는 대용량 원본 캐시 `data/raw/summary_statistics/`와 비압축 `results/coloc/*/harmonized.tsv`가 없습니다. 정제 자료를 이용한 위 재분석은 가능하지만, **원본 누락 감사와 기존 전체 해시 검증에는 제외 파일의 복구·재생성이 필요**합니다. 구간 원본·발현 자료의 오프라인 수집은 해당 원본 캐시가 이미 있을 때만 가능합니다. `results/demo/`는 합성 자료 결과이며 실제 후보표에 포함하지 않습니다.

## 자동 검사와 검증 범위

GitHub Actions는 `main` 푸시, PR, 수동 실행 시 합성 자료 검사를 수행합니다. [Python 단위 테스트](../.github/workflows/python-tests.yml)는 Ubuntu의 Python 3.11·3.14에서 실행합니다. [R 검사](../.github/workflows/r-tests.yml)의 기본 작업은 Ubuntu의 R 4.6.1에서 입력값과 대립유전자 정렬, 전체 구간·순방향 대립유전자·자료 출처·유전체 빌드 조건을 확인합니다. 이 기본 검사는 `coloc` 설치 없이 항상 실행하며, 예상한 오류 문구와 출력 디렉터리가 생성되지 않는지 확인합니다.

두 R 작업은 설치할 패키지를 줄이기 위해 CI 실행기의 [APT 설정](../.github/apt-r-ci.conf)을 먼저 적용합니다. 명시한 패키지와 필수 의존성은 설치하고 권장 패키지의 자동 설치를 생략하며, 적용 여부를 확인합니다. 다운로드 재시도·응답 대기는 실행기의 미러 전환 정책을 사용하고 설정값을 로그에 기록합니다. 이 설정은 Ubuntu CI 실행기에만 적용됩니다.

별도의 [R 모형 통합 검사](../tests/run_coloc_smoke.R)는 Ubuntu 24.04·R 4.6.1에서 `coloc 5.2.3`을 실제 실행합니다. [32개 패키지 버전 목록](../tests/coloc/package_versions.tsv)과 [2026-09-23 고정 저장소](https://packagemanager.posit.co/cran/2026-09-23)를 사용해 의존성을 설치하고 모든 버전을 확인합니다. 보존된 합성 입력의 6개 분석·30개 posterior를 상대 허용오차 `1e-10`으로 대조하며, 대립유전자 부호 정렬·QC도 검사합니다. 생성 파일은 R 임시 폴더에 저장합니다. 이 환경 목록은 CI 전용이며, 과거 연구 환경은 각 실행의 `sessionInfo.txt`에 별도로 보존합니다. 실제 자료 재분석은 CI에 포함하지 않습니다.

고정된 R 통합 검사를 로컬에서 실행하려면 **별도 체크아웃**에서 아래 명령을 사용하세요. 설치 명령은 `.Rlib/`의 다른 버전 패키지를 목록의 버전으로 교체합니다. 지원 환경은 Windows의 R 4.6.1 또는 CI와 같은 Ubuntu 24.04·R 4.6.1이며, 첫 설치에는 네트워크가 필요합니다.

```powershell
Rscript --vanilla tests/coloc/setup.R
Rscript --vanilla tests/run_coloc_smoke.R
```

[Python posterior 회귀 테스트](../tests/test_coloc_posteriors.py)는 보존된 [합성 입력](../results/demo/harmonized.tsv)과 [R 결과](../results/demo/coloc_sensitivity.tsv)를 사용해 독립 ABF·H0–H4 계산을 대조합니다. 공유·분리 신호 2개 조합의 사전확률 3개 설정, 총 6개 결과의 모든 posterior를 상대 허용오차 `1e-10`으로 확인하며, 별도의 1·2개 SNP 예제로 H3의 서로 다른 원인 변이 조합도 점검합니다. 기준 결과의 환경은 [R 4.6.1 / coloc 5.2.3 기록](../results/demo/sessionInfo.txt)에 있습니다. 추가 패키지 설치·네트워크·결과 파일 갱신 없이 실행하며, 현재 R 모형을 다시 실행하거나 실제 자료 분석을 재검증하는 검사는 아닙니다.

## 핵심 작업과 확인 근거

| 작업 | 구현·확인 내용 | 근거 |
|---|---|---|
| 공개 자료 수집 | GWAS·GTEx 구간 통계 확보, 출처·자료 가용성 기록 | [수집 코드](../scripts/acquire_regional_sumstats.py) · [확보 기록](DATA_ACQUISITION.md) |
| 분석 입력 정렬 | 좌표·대립유전자 정렬, 중복·결측 QC, 공통 입력 구성 | [정렬 코드](../scripts/harmonize_regional_sumstats.py) · [QC·정렬 기준](DATA_HARMONIZATION.md) |
| 통계 분석·계산 검증 | `coloc` 3개 prior 설정과 Python ABF·H0–H4 재계산 | [R 실행 코드](../scripts/05_run_real_coloc.R) · [Python 검증 코드](../scripts/report_real_coloc.py) · [검증 수치](../results/final/final_summary.json) |
| 후보 추적·보고 | 미분석 후보도 보존, 원본 누락 대조, 후보별 제한과 보고서 기록 | [최종 후보표](../results/final/candidates.tsv) · [누락 점검](PREVIOUS_STAGE_AUDIT.md) · [최종 검증 기록](../results/final/final_validation.json) |

## 결과·발표 자료 찾아보기

|목적|자료|
|---|---|
|연구를 한눈에 보기|[한 장 요약 PNG](../reports/overview/research_overview.png) · [PDF](../reports/overview/research_overview.pdf)|
|최종 결과와 해석 확인|[최종 보고서 Markdown](../reports/final_report.md) · [HTML](../reports/final_report.html)|
|후보별 수치 확인|[전체 102개 유전자](../results/final/candidates.tsv) · [147개 조합·효과 방향·제한](../results/final/candidate_groups.tsv)|
|후보별 후속 연구 확인|[문헌 대조와 검증 질문](../reports/candidate_followup.md) · [9개 유전자 비교표](../results/followup/candidate_review.tsv) · [11개 조합 검토표](../results/followup/group_review.tsv)|
|공위치 분석 근거 확인|[방법·결과 문서](COLOC_RESULTS.md) · [검색 가능한 HTML 보고서](../reports/coloc_report.html)|
|사전확률 민감도 보기|[우선 후보 11개 조합의 그림 PNG](../reports/final_candidate_sensitivity.png) · [PDF](../reports/final_candidate_sensitivity.pdf)|
|처음 보는 사람에게 설명|[6쪽 소개 PDF](../reports/introduction/research_intro.pdf) · [웹 문서](../reports/introduction/research_intro.html) · [3분 설명문](../reports/introduction/research_intro_script.md)|
|발표 자료 활용|[연구 발표 PowerPoint](../reports/presentation/GWAS_First_Lab_Presentation_CRC_completed.pptx)|
|초기 중첩 탐색 확인|[초기 보고서](../reports/public_report.html) · [변이별 근거표](../results/public/variant_gene_evidence.tsv)|

GitHub에서는 Markdown·PNG·PDF를 바로 살펴볼 수 있습니다. HTML 보고서는 저장소를 내려받은 뒤 브라우저에서 열면 표 검색과 상대 경로 링크를 사용할 수 있습니다.
