#!/usr/bin/env bash
# ==============================================================================
# setup_public_hg002_sandbox.sh
# 회사 서버 데이터 없이도 개인 PC(WSL2 Ubuntu)나 노트북에서 즉시 실습할 수 있도록,
# 공개된 PacBio Revio HG002 데이터(5mC 메틸화 및 haplotag 포함)와 NIST GIAB 정답 VCF에서
# chr20의 1Mb 구간만 원격 스트리밍 추출하여 로컬 샌드박스를 구축합니다.
#
# 총 다운로드 용량: 약 35~45 MB (80GB 원본을 통째로 받지 않음)
# 실행 방법:
#   conda activate hifi-playbook
#   bash scripts/setup_public_hg002_sandbox.sh
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

LOCAL_BASE="${1:-${HOME}/hifi_local_hg002}"
REGION="${2:-chr20:10000000-11000000}"
THREADS="${THREADS:-4}"

CHR="${REGION%%:*}"
if [[ "${CHR}" != "chr20" ]]; then
  echo "[안내] 기본 참조서열 다운로드는 chr20 기준입니다 (요청 구간: ${REGION})."
fi

# 검증된 공식 공개 URL (PacBio Revio HG002 + NIST GIAB v4.2.1 + UCSC hg38 chr20)
UCSC_CHR_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/${CHR}.fa.gz"
PACBIO_HG002_BAM_URL="https://downloads.pacbcloud.com/public/revio/2022Q4/WGS-variant-pipeline-analysis/alignments/HG002.GRCh38.haplotagged.bam"
GIAB_TRUTH_VCF_URL="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"

for cmd in curl samtools bcftools bgzip; do
  if ! command -v "${cmd}" >/dev/null 2>&1; then
    echo "[ERROR] 필수 명령어가 없습니다: ${cmd} (먼저 conda activate hifi-playbook 실행)" >&2
    exit 1
  fi
done

mkdir -p "${LOCAL_BASE}"/{ref,upstream}
cd "${LOCAL_BASE}"

echo "=================================================================="
echo " 공개 PacBio Revio HG002 1Mb 로컬 연습장 구축"
echo " - 설치 경로: ${LOCAL_BASE}"
echo " - 대상 구간: ${REGION}"
echo "=================================================================="

# 1. 단일 염색체 참조유전체 다운로드 (~20MB 압축 -> ~64MB 해제) 및 인덱싱
if [[ ! -s "ref/${CHR}.fa" ]]; then
  echo "[1/4] UCSC ${CHR}.fa.gz 다운로드 및 압축 해제 (~20MB)..."
  curl -fL "${UCSC_CHR_URL}" | gzip -dc > "ref/${CHR}.fa"
  samtools faidx "ref/${CHR}.fa"
fi

if command -v pbmm2 >/dev/null 2>&1 && [[ ! -s "ref/${CHR}.pbmm2.mmi" ]]; then
  echo "[1/4] pbmm2 고속 인덱스(.mmi) 생성 중 (~2초)..."
  pbmm2 index "ref/${CHR}.fa" "ref/${CHR}.pbmm2.mmi" --preset HIFI
fi

# 2. PacBio Revio HG002 원격 BAM에서 지정된 1Mb 구간만 스트리밍 추출 (~15MB)
if [[ ! -s "upstream/HG002_slice.haplotagged.bam" ]]; then
  echo "[2/4] PacBio 공식 클라우드에서 ${REGION} 구간 리드만 원격 스트리밍 추출 중..."
  samtools view -@ "${THREADS}" -bh -X \
    "${PACBIO_HG002_BAM_URL}" \
    "${PACBIO_HG002_BAM_URL}.bai" \
    "${REGION}" > "upstream/HG002_slice.haplotagged.bam"
  samtools index "upstream/HG002_slice.haplotagged.bam"
fi

# 3. NIST GIAB HG002 표준 정답 VCF에서 동일 1Mb 구간 추출
if [[ ! -s "upstream/HG002_slice.truth.vcf.gz" ]]; then
  echo "[3/4] NIST GIAB HG002 v4.2.1 정답 VCF에서 ${REGION} 구간 추출 중..."
  bcftools view -r "${REGION}" -Oz \
    -o "upstream/HG002_slice.truth.vcf.gz" \
    "${GIAB_TRUTH_VCF_URL}"
  bcftools index -t "upstream/HG002_slice.truth.vcf.gz"
fi

# 원격 추출 시 현재 디렉터리에 남은 원격 인덱스 캐시 정리
rm -f ./*.bam.bai ./*.vcf.gz.tbi

# 4. config/practice.env 자동 생성 후 make_sandbox.sh 실행
ENV_FILE="${REPO_ROOT}/config/practice.env"
if [[ -f "${ENV_FILE}" ]]; then
  cp "${ENV_FILE}" "${ENV_FILE}.bak"
  echo "[안내] 기존 config/practice.env를 config/practice.env.bak으로 백업했습니다."
fi

cat <<EOF > "${ENV_FILE}"
# 자동 생성됨 (setup_public_hg002_sandbox.sh)
export SANDBOX_DIR="${LOCAL_BASE}/sandbox_hg002"
export SAMPLE_ID="HG002"
export REGION="${REGION}"
export THREADS=${THREADS}

export REF_FA="${LOCAL_BASE}/ref/${CHR}.fa"
export REF_MMI="${LOCAL_BASE}/ref/${CHR}.pbmm2.mmi"
export TRF_BED=""
export TRGT_CATALOG_BED=""

export PROD_BAM="${LOCAL_BASE}/upstream/HG002_slice.haplotagged.bam"
export PROD_SMALL_VCF="${LOCAL_BASE}/upstream/HG002_slice.truth.vcf.gz"
export PROD_SV_VCF=""

export CONTAINER_ENGINE="docker"
export DEEPVARIANT_SIF=""
export DEEPVARIANT_DOCKER="google/deepvariant:1.8.0"
export BIND_PATHS="${HOME}:${HOME}"
EOF

echo "[4/4] 체크포인트 샌드박스 생성 실행 (make_sandbox.sh)..."
bash "${REPO_ROOT}/scripts/make_sandbox.sh"

echo ""
echo "[완료] 이제 jupyter lab (또는 VS Code)에서 notebooks/00 ~ 08 노트북을 실행하세요. (README 3-3 참고)"
