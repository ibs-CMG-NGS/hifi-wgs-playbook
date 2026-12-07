# [데이터 요청서] PacBio HiFi WGS 플레이북 로컬 실습용 1Mb 중간생성물 번들 요청

* **요청 발신 노드:** `laptop`
* **전송 채널:** `cmg-passbox` (`--intent dataset --to laptop`)
* **목적:** 로컬 환경(WSL2)에서 PacBio 공식 툴체인(`pbmm2`, `DeepVariant`, `sawfish`/`pbsv`, `HiPhase`, `pb-CpG-tools`, `TRGT`, `hifiasm`) 전 과정을 1~5초 내에 실습·검증하기 위한 **초소형(약 30~50MB) 실전 중간생성물 슬라이스** 확보

---

## 1. 보안 및 용량 최적화 원칙 (필독)

1. **전장유전체 원본 반출 금지:** 수십 GB 크기의 전체 BAM/VCF는 전송하지 마시고, **단일 염색체(권장: `chr20`) 내 1Mb 구간만 슬라이싱**해 주세요.
2. **샘플 비식별화(익명화):** 동봉된 `package_for_passbox.sh` 스크립트는 BAM 헤더(`@RG SM:`), **VCF `##` 메타 헤더(샘플명 및 컨테이너 경로)**, **리드 이름(QNAME)**을 자동으로 `PRACTICE_01`/`read_000001` 형태로 익명화하고 `--no-PG`로 `@PG` 경로 기록을 완전히 제거합니다.
3. **권장 추출 구간 조건:** 종(사람 `chr20` / 마우스 `chr19` 등)에 무관하게 표준 상염색체 중 **실제 `PASS` 구조변이(100bp~5kb DEL 또는 INS)가 포함된 1Mb 구간**을 `--region auto`가 자동 탐색하며, `.bed.gz` 및 인덱스 없는 파일·심볼릭 링크도 안전하게 처리합니다.

---

## 2. 요청 파일 목록 (완료된 PacBio HiFi 인간 WGS 분석 1건 기준)

동봉된 패키징 스크립트 실행 시 아래 파일들이 `hifi_playbook_bundle.tar.gz` 하나로 묶입니다.

| 구분 | 서버 원본 파일 (예시) | 번들 내 추출 결과물 | 예상 크기 | 용도 |
| :---: | :--- | :--- | :---: | :--- |
| **필수 1** | `*.haplotagged.bam` (또는 `pbmm2` 정렬 BAM) + `.bai` | `upstream/sample_slice.haplotagged.bam` (+`.bai`) | ~15 MB | `MM`/`ML`(5mC), `HP`/`PS` 포함 리드 원본 |
| **필수 2** | 파이프라인에서 사용한 `GRCh38.fa` | `ref/chr20.fa.gz` (대상 염색체 1개만 추출) | ~20 MB | 서버와 100% 동일한 참조서열/좌표계 보장 |
| **권장 1** | `*.deepvariant.vcf.gz` (또는 `.phased.vcf.gz`) | `upstream/sample_slice.small_var.vcf.gz` (+`.tbi`) | < 1 MB | Small Variant 정답지 및 `HiPhase` 입력 |
| **권장 2** | `sawfish` (`genotyped.sv.vcf.gz`) 또는 `*.pbsv.vcf.gz` | `upstream/sample_slice.sv.vcf.gz` (+`.tbi`) | < 1 MB | SV 호출 정답지 및 구간 자동 선정 |
| **선택 1** | 서버 공용 `trf.bed` 및 `TRGT` 카탈로그 `.bed` | `ref/trf.region.bed`, `ref/trgt_catalog.region.bed` | < 1 MB | `pbsv` 및 `TRGT` 반복서열 분석용 |
| **자동** | 서버 설치 도구 버전 스냅샷 | `server_versions.txt`, `bundle_meta.env`, `SHA256SUMS` | 수 KB | 서버-로컬 버전 일치 확인용 |

---

## 3. 서버(또는 데스크탑) 측 작업 절차 (원클릭 실행)

이 요청 폴더에 함께 들어 있는 **`package_for_passbox.sh`**를 사용해 아래 2단계만 실행해 주시면 됩니다.

### Step 1. 서버에서 1Mb 번들 생성 (`package_for_passbox.sh`)

```bash
# 완료된 샘플 1개의 경로만 지정해 실행 (--region auto는 SV VCF에서 chr20 내 실제 SV 포함 1Mb 구간을 자동 선택)
bash package_for_passbox.sh \
  --bam /path/to/completed_sample.haplotagged.bam \
  --ref /path/to/GRCh38.fa \
  --small-vcf /path/to/completed_sample.deepvariant.vcf.gz \
  --sv-vcf /path/to/completed_sample.sawfish.vcf.gz \
  --trf-bed /path/to/human_GRCh38_no_alt_analysis_set.trf.bed \
  --trgt-bed /path/to/adotto_repeats.hg38.bed \
  --region auto \
  --out ./hifi_playbook_bundle.tar.gz
```

> **참고:** `--sv-vcf`, `--trf-bed`, `--trgt-bed`가 없으면 해당 인자를 생략해도 정상 동작하며(기본 구간 `chr20:10000000-11000000` 사용), 특정 구간을 직접 지정하려면 `--region chr20:15000000-16000000`처럼 넘기면 됩니다.

### Step 2. 생성된 번들을 `passbox`로 `laptop`에 회신

```bash
passbox setup --json
passbox send \
  --to laptop \
  --intent dataset \
  --note "HiFi WGS Playbook 1Mb 실습 번들 (익명화 완료)" \
  ./hifi_playbook_bundle.tar.gz
```
