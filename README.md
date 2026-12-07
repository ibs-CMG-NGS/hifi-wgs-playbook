# PacBio HiFi Long-Read WGS 실행형 플레이북 (`hifi-wgs-playbook`)

AI 에이전트(바이브 코딩)의 분석 생산성은 그대로 유지하면서도, **PacBio 공식 툴체인의 동작 원리와 리눅스 CLI 트러블슈팅 역량**을 실전 수준으로 다지기 위한 실행형 개인 플레이북입니다.

---

## 1. 핵심 설계 철학: 왜 '체크포인트 샌드박스'인가?

전체 인간 WGS(60~100GB BAM)로 연습하면 명령어 하나를 시험하는 데 수십 분~수 시간이 걸려 연습 자체가 부담이 됩니다. 반대로 무작위 리드 몇 개만 뽑으면 커버리지가 깨져 변이 검출이나 페이징이 동작하지 않습니다.

이 저장소는 **이미 실제 분석이 끝난 샘플의 중간·최종 생성물에서 특정 1Mb 구간만 10초 만에 정밀 가공해 '미니 실습 키트(Sandbox)'로 변환**하는 방식을 사용합니다.

```text
[실제 분석 완료 샘플 (80GB+)] ──(scripts/make_sandbox.sh, ~10초)──▶ [1Mb 샌드박스 키트 (~15MB)]
  ├─ sample.haplotagged.bam      ─┬─▶ checkpoints/00_raw.hifi.ubam              (정렬 전 Revio uBAM 복원: MM/ML, @RG 보존)
  │                               ├─▶ checkpoints/01_aligned.clean.bam          (pbmm2 직후 상태: HP/PS 태그만 제거)
  │                               └─▶ truth/prod_haplotagged.bam                (HiPhase 정답지 & 5mC/TRGT 즉시 입력용)
  ├─ sample.deepvariant.vcf.gz   ─┬─▶ checkpoints/02_small_var.unphased.vcf.gz  (0|1 → 0/1 역변환: HiPhase 실습 입력용)
  │                               └─▶ truth/prod_small_var.vcf.gz               (DeepVariant 정답지)
  ├─ sample.sawfish.vcf.gz       ─┬─▶ checkpoints/03_sv.unphased.vcf.gz         (HiPhase 통합 페이징 입력용)
  │                               └─▶ truth/prod_sv.vcf.gz                      (SV 호출 정답지)
  └─ GRCh38.fa                   ───▶ resources/ref_region.fa                   (hifiasm 어셈블리 0.1초 재정렬용 1Mb 참조서열)
```

### 이 방식이 주는 4가지 이점
1. **원하는 단계부터 즉시 진입 (부담 제로):** 오늘 `HiPhase`나 `sawfish`만 5분 연습하고 싶다면 앞선 정렬·`DeepVariant` 과정을 기다릴 필요 없이 `checkpoints/` 파일로 04·05번 노트북부터 바로 실행할 수 있습니다.
2. **초경량 국소 De novo Assembly (`hifiasm` 5초 완주):** 전장유전체에서는 RAM 120GB+와 수 시간이 필요한 `hifiasm`도 1Mb 샌드박스 리드(`00_raw.hifi.fastq.gz`) + `-f0` 옵션을 조합하면 RAM 200MB 미만, 3~5초 만에 `hap1`/`hap2` 컨티그로 조립됩니다.
3. **100% 실전 데이터 특성 유지:** 실제 Revio 장비에서 나온 `MM`/`ML`(5mC 메틸화 태그), `@RG`, 30x 커버리지, 실제 이형접합(Het) SNV/SV 분포가 그대로 살아 있습니다.
4. **내장 정답지(`truth/`) 자가 채점:** 내가 직접 타이핑해 얻은 VCF/BAM을 실전 파이프라인이 만든 `truth/` 결과와 `bcftools isec` 등으로 즉시 대조해 정확도를 검증합니다.

---

## 2. 다루는 PacBio 공식 툴체인 및 노트북 구성

개인용 래퍼(Wrapper) 스크립트를 만들지 않고, 실무 표준 워크플로우(WDL/Snakemake) 내부에서 실제로 호출되는 **PacBio 공식 CLI**를 투명하게 다룹니다.

```text
hifi-wgs-playbook/
├── config/
│   ├── environment.yml                          # WSL2(Ubuntu)/Linux 원클릭 Conda/Mamba 환경 명세서
│   └── practice.env.example                     # 서버/로컬 경로 및 컨테이너 설정 템플릿
├── docs/
│   └── passbox_request/
│       ├── REQUEST.md                           # 서버 발송용 1Mb 중간생성물 데이터 요청서
│       └── package_for_passbox.sh               # 서버 측 비식별화 + 1Mb 번들(.tar.gz) 자동 패키징 스크립트
├── scripts/
│   ├── make_sandbox.sh                          # 분석 생성물 → 1Mb 체크포인트 키트 자동 구축기
│   ├── setup_public_hg002_sandbox.sh            # [서버 불필요] 공개 Revio HG002 1Mb 원격 스트리밍 구축기
│   ├── import_passbox_bundle.sh                 # [passbox 수신 후] 서버 번들 자동 풀기 & 로컬 환경 세팅기
│   └── clean_notebook_outputs.py                # Git 커밋 전 노트북 과다 출력 정리 도구
└── notebooks/
    ├── 00_background_linux_and_formats.ipynb    # [입문 기본기] 포맷(FASTA/FASTQ/BED/VCF), 라이센스안전 Conda, CLI 파싱, seqtk
    ├── 01_ubam_qc_and_sandbox.ipynb             # Revio uBAM 해부(MM/ML, rq, @RG), 샌드박스 생성, 리드 검증
    ├── 02_pbmm2_alignment_and_bam_qc.ipynb      # pbmm2 인덱싱/정렬(vs minimap2), flagstat/depth/coverage -m, 에러 훈련
    ├── 03_small_variants_deepvariant.ipynb      # DeepVariant(--model_type=PACBIO --regions) & bcftools 검증
    ├── 03b_variant_annotation_snpeff.ipynb      # [변이 해석] SnpEff 기능 주석(ANN), HIGH/MODERATE 유전자 집계
    ├── 04_sv_cnv_sawfish_pbsv.ipynb             # sawfish(discover/joint-call) & pbsv 비교, SV VCF 해부
    ├── 05_phasing_and_haplotype_analysis.ipynb  # HiPhase 페이징, Cis/Trans(Compound Het) 판별, HP BAM 분리, Paraphase
    ├── 06_epigenetics_5mc_and_trgt.ipynb        # pb-CpG-tools 일배체형별 5mC 메틸화, 차등 메틸화(ASM), TRGT 반복서열
    ├── 07_denovo_assembly_hifiasm.ipynb         # hifiasm(-f0) 어셈블리, GFA->FASTA/N50, 컨티그 vs 리드 SV 교차 비교
    └── 08_troubleshooting_and_cli_drills.ipynb  # 방어적 Bash(pipefail), 실전 에러 재현(Break & Fix), 원라이너 9선
```

각 노트북은 일관되게 다음 4단계 구조를 따릅니다:
1. **개념 & 핵심 플래그 30초 해부:** 왜 이 옵션을 쓰는지 핵심만 요약
2. **진입 경로 선택 (Checkpoint vs 직접 생성):** 바쁠 때는 `checkpoints/` 파일로 즉시 시작
3. **실행 & 실전 정답지(`truth/`) 비교:** 정상 출력 기준값 확인 및 파이프라인 결과와 대조
4. **고장 내고 고치기 (Break & Fix):** 현장에서 가장 자주 겪는 에러를 일부러 내보고 디버깅

---

## 3. 빠른 시작 가이드 (로컬 WSL2 & 서버 겸용)

### 공통 사전 준비: 로컬 PC(Windows WSL2 Ubuntu) 또는 리눅스에 라이센스 안전한 툴체인 설치
> **라이센스 안전 원칙:** 상업용/회사 환경에서 Anaconda `defaults` 채널 라이센스 이슈를 피하기 위해 반드시 **Miniforge** + **`conda-forge` / `bioconda` (`nodefaults`)**만 사용합니다.
```bash
# Miniforge에서 defaults 채널 없이 conda-forge / bioconda만 사용하도록 설정
conda config --add channels conda-forge
conda config --add channels bioconda
conda config --set channel_priority strict

mamba env create -f config/environment.yml    # 또는 conda env create -f config/environment.yml
conda activate hifi-playbook
python -m bash_kernel.install --user
```

이후 상황에 따라 아래 **3가지 경로 중 하나**만 선택하면 즉시 노트북(`00`~`08`)을 실행할 수 있습니다.

### 경로 A. 집/개인 노트북(WSL2)에서 서버 데이터 없이 바로 시작 (공개 Revio HG002 활용)
PacBio 공식 클라우드의 HG002 Revio 데이터와 NIST GIAB 정답 VCF에서 `chr20` 1Mb 구간(~35MB)만 스트리밍 추출해 로컬 연습장을 자동 구축합니다.
```bash
bash scripts/setup_public_hg002_sandbox.sh
```

### 경로 B. `passbox`로 서버의 실제 분석 중간생성물(비식별화 1Mb 번들)을 로컬로 가져와 시작
1. **로컬(`laptop`)에서 요청서 발송:** `docs/passbox_request/` 폴더를 대상 노드(`desktop` / `server1` / `server2`)로 전송합니다.
   ```bash
   passbox setup --json
   passbox send --to server1 --intent request --note "HiFi Playbook 1Mb 실습 번들 요청" ./docs/passbox_request
   ```
2. **서버에서 패키징 후 회신:** 수신된 `package_for_passbox.sh`를 실행하면 `chr20` 내 실제 SV 포함 1Mb 구간과 단일 염색체 참조서열만 추출하고 샘플 ID를 `PRACTICE_01`로 익명화해 `hifi_playbook_bundle.tar.gz`(~35MB)로 묶어 줍니다.
3. **로컬(`laptop`) 수신 및 자동 세팅:**
   ```bash
   passbox pull --all --ack --json
   # WSL2 터미널에서 실행 (passbox-inbox 내 최신 번들 자동 인식)
   bash scripts/import_passbox_bundle.sh
   ```

### 경로 C. 회사 데스크탑에서 분석 서버(Remote-SSH)에 직접 접속해 실행
```bash
cp config/practice.env.example config/practice.env
vi config/practice.env        # REF_FA, REF_MMI, PROD_BAM 경로 입력
bash scripts/make_sandbox.sh  # 원하는 구간 지정 가능: bash scripts/make_sandbox.sh chr17:43000000-44000000
```

---

## 4. 실전 운영 4원칙

1. **역할 분리:** 노트북은 1~2분 내 끝나는 **1Mb 샌드박스 학습·명령어 검증 전용**입니다. 전체 WGS 본 분석은 네트워크 단절에도 안전한 `tmux` + 표준 워크플로우 매니저(WDL / Snakemake / Nextflow)에서 실행합니다.
2. **방어적 파이프라인 습관:** 모든 다단 파이프(`|`) 앞에는 `set -euo pipefail`을 선언해 앞 단계 도구의 조용한 실패(OOM 등)가 빈 BAM 파일로 넘어가는 사고를 차단합니다.
3. **원본 보호:** 실전 분석 폴더에서 직접 실습하지 않고, 항상 `make_sandbox.sh`로 분리된 `$SANDBOX_DIR` 안에서만 파일을 생성·수정합니다.
4. **Git 경량 유지:** 대량 출력 명령어 뒤에는 `| head -n 20`을 붙이고, 커밋 전 `python3 scripts/clean_notebook_outputs.py`로 긴 로그를 정리해 저장소를 가볍게 유지합니다.
