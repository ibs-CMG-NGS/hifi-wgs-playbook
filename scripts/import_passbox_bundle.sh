#!/usr/bin/env bash
# ==============================================================================
# import_passbox_bundle.sh
# passbox로 수신한 서버 번들(hifi_playbook_bundle.tar.gz)을 WSL2 로컬 환경에 풀고,
# 참조서열 인덱싱(faidx, pbmm2 mmi) + config/practice.env 설정 + 샌드박스 구축까지
# 한 번에 완료합니다.
#
# 사용법 (WSL2 Ubuntu 터미널에서 실행):
#   conda activate hifi-playbook
#   bash scripts/import_passbox_bundle.sh [번들_tar.gz_경로] [설치_폴더]
#   (인자 생략 시 $PASSBOX_INBOX 또는 /mnt/c/Users/<윈도우사용자>/passbox-inbox 아래
#    최신 hifi_playbook_bundle*.tar.gz 자동 탐색)
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

TAR_PATH="${1:-}"
DEST_BASE="${2:-${HOME}/hifi_from_server}"
THREADS="${THREADS:-4}"

if [[ -z "${TAR_PATH}" ]]; then
  INBOXES=()
  [[ -n "${PASSBOX_INBOX:-}" ]] && INBOXES+=("${PASSBOX_INBOX}")
  for d in /mnt/c/Users/*/passbox-inbox; do [[ -d "${d}" ]] && INBOXES+=("${d}"); done
  if (( ${#INBOXES[@]} > 0 )); then
    TAR_PATH=$(find "${INBOXES[@]}" -type f -name "hifi_playbook_bundle*.tar.gz" -printf "%T@ %p\n" 2>/dev/null \
      | sort -nr | head -n 1 | cut -d' ' -f2- || true)
  fi
fi

if [[ -z "${TAR_PATH}" || ! -f "${TAR_PATH}" ]]; then
  echo "[ERROR] 번들 파일(hifi_playbook_bundle.tar.gz)을 찾을 수 없습니다." >&2
  echo "  사용법: bash scripts/import_passbox_bundle.sh /path/to/hifi_playbook_bundle.tar.gz" >&2
  exit 1
fi

echo "=================================================================="
echo " 서버 번들 로컬 반입 및 샌드박스 자동 세팅"
echo " - 입력 번들: ${TAR_PATH}"
echo " - 설치 위치: ${DEST_BASE}"
echo "=================================================================="

mkdir -p "${DEST_BASE}"
tar -xzf "${TAR_PATH}" -C "${DEST_BASE}"

BUNDLE_ROOT="${DEST_BASE}/hifi_playbook_bundle"
if [[ -f "${BUNDLE_ROOT}/SHA256SUMS" ]] && command -v sha256sum >/dev/null 2>&1; then
  echo "[1/4] SHA256 무결성 검증..."
  (cd "${BUNDLE_ROOT}" && sha256sum -c SHA256SUMS)
fi

# shellcheck disable=SC1091
source "${BUNDLE_ROOT}/bundle_meta.env"

REF_GZ="${BUNDLE_ROOT}/ref/${BUNDLE_CHR}.fa.gz"
REF_FA="${BUNDLE_ROOT}/ref/${BUNDLE_CHR}.fa"
REF_MMI="${BUNDLE_ROOT}/ref/${BUNDLE_CHR}.pbmm2.mmi"

echo "[2/4] 참조서열(${BUNDLE_CHR}) 압축 해제 및 인덱싱..."
gzip -dc "${REF_GZ}" > "${REF_FA}"
samtools faidx "${REF_FA}"

if command -v pbmm2 >/dev/null 2>&1; then
  pbmm2 index "${REF_FA}" "${REF_MMI}" --preset HIFI
fi

SMALL_VCF=""
[[ -f "${BUNDLE_ROOT}/upstream/sample_slice.small_var.vcf.gz" ]] && SMALL_VCF="${BUNDLE_ROOT}/upstream/sample_slice.small_var.vcf.gz"
SV_VCF=""
[[ -f "${BUNDLE_ROOT}/upstream/sample_slice.sv.vcf.gz" ]] && SV_VCF="${BUNDLE_ROOT}/upstream/sample_slice.sv.vcf.gz"
TRF_BED=""
[[ -f "${BUNDLE_ROOT}/ref/trf.region.bed" ]] && TRF_BED="${BUNDLE_ROOT}/ref/trf.region.bed"
TRGT_BED=""
[[ -f "${BUNDLE_ROOT}/ref/trgt_catalog.region.bed" ]] && TRGT_BED="${BUNDLE_ROOT}/ref/trgt_catalog.region.bed"

ENV_FILE="${REPO_ROOT}/config/practice.env"
[[ -f "${ENV_FILE}" ]] && cp "${ENV_FILE}" "${ENV_FILE}.bak"

echo "[3/4] config/practice.env 자동 기록..."
cat <<EOF > "${ENV_FILE}"
# 자동 생성됨 (import_passbox_bundle.sh)
export SANDBOX_DIR="${DEST_BASE}/sandbox"
export SAMPLE_ID="${BUNDLE_SAMPLE_ID}"
export REGION="${BUNDLE_REGION}"
export THREADS=${THREADS}

export REF_FA="${REF_FA}"
export REF_MMI="${REF_MMI}"
export TRF_BED="${TRF_BED}"
export TRGT_CATALOG_BED="${TRGT_BED}"

export PROD_BAM="${BUNDLE_ROOT}/upstream/sample_slice.haplotagged.bam"
export PROD_SMALL_VCF="${SMALL_VCF}"
export PROD_SV_VCF="${SV_VCF}"

export CONTAINER_ENGINE="docker"
export DEEPVARIANT_SIF=""
export DEEPVARIANT_DOCKER="google/deepvariant:1.8.0"
export BIND_PATHS="${HOME}:${HOME}"
EOF

echo "[4/4] 체크포인트 샌드박스 구축 실행 (make_sandbox.sh)..."
bash "${REPO_ROOT}/scripts/make_sandbox.sh"

echo ""
echo "=== [참고: 서버에 설치된 분석 도구 버전 기록] ==="
cat "${BUNDLE_ROOT}/server_versions.txt"
echo "=================================================================="
echo "[준비 완료] 이제 jupyter lab (또는 VS Code)에서 notebooks/00 ~ 08 노트북을 실행하세요. (README 3-3 참고)"
