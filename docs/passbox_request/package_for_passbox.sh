#!/usr/bin/env bash
# ==============================================================================
# package_for_passbox.sh (v2)
# 서버의 완료된 PacBio HiFi WGS 분석 파일에서 1Mb 구간 + 단일 염색체 참조서열만 추출하고
# 완전 비식별화(샘플명, VCF ## 헤더, @PG 경로, 리드 QNAME 익명화)하여
# passbox 전송용 초경량 번들(.tar.gz)을 생성합니다.
# ==============================================================================

set -euo pipefail

BAM=""
REF=""
SMALL_VCF=""
SV_VCF=""
TRF_BED=""
TRGT_BED=""
REGION="auto"
SAMPLE_ALIAS="PRACTICE_01"
ANONYMIZE_READS=1
OUT_TAR="./hifi_playbook_bundle.tar.gz"
THREADS=4

usage() {
  cat <<EOF
사용법:
  bash package_for_passbox.sh --bam <BAM> --ref <REF_FA> [옵션]

필수 인자:
  --bam <FILE>          완료된 정렬/haplotagged BAM 경로 (심볼릭 링크 자동 해석)
  --ref <FILE>          참조유전체 FASTA 경로 (.fai 권장)

선택 인자:
  --small-vcf <FILE>    DeepVariant VCF(.vcf.gz) 경로
  --sv-vcf <FILE>       sawfish 또는 pbsv VCF(.vcf.gz) 경로
  --trf-bed <FILE>      pbsv용 Tandem Repeat BED 경로 (.bed 및 .bed.gz 모두 지원)
  --trgt-bed <FILE>     TRGT용 카탈로그 BED 경로 (.bed 및 .bed.gz 모두 지원)
  --region <STR>        추출 구간 (예: chr20:10000000-11000000 또는 auto, 기본값: auto)
  --sample-alias <STR>  익명화할 샘플 이름 (기본값: PRACTICE_01)
  --keep-read-names     리드 이름(QNAME) 익명화를 끄고 원본 PacBio 무비 ID 유지
  --threads <INT>       스레드 수 (기본값: 4)
  --out <FILE>          출력 tar.gz 경로 (기본값: ./hifi_playbook_bundle.tar.gz)
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --bam) BAM="$2"; shift 2 ;;
    --ref) REF="$2"; shift 2 ;;
    --small-vcf) SMALL_VCF="$2"; shift 2 ;;
    --sv-vcf) SV_VCF="$2"; shift 2 ;;
    --trf-bed) TRF_BED="$2"; shift 2 ;;
    --trgt-bed) TRGT_BED="$2"; shift 2 ;;
    --region) REGION="$2"; shift 2 ;;
    --sample-alias) SAMPLE_ALIAS="$2"; shift 2 ;;
    --keep-read-names) ANONYMIZE_READS=0; shift 1 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --out) OUT_TAR="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "[ERROR] 알 수 없는 옵션: $1" >&2; usage; exit 1 ;;
  esac
done

if [[ -z "${BAM}" || -z "${REF}" ]]; then
  echo "[ERROR] --bam 과 --ref 는 필수입니다." >&2
  usage
  exit 1
fi

for cmd in samtools bgzip tar awk sed; do
  if ! command -v "${cmd}" >/dev/null 2>&1; then
    echo "[ERROR] 필수 명령어가 없습니다: ${cmd}" >&2
    exit 1
  fi
done

resolve_path() {
  if command -v readlink >/dev/null 2>&1; then
    readlink -f "$1"
  else
    echo "$1"
  fi
}

cat_maybe_gz() {
  if [[ "$1" == *.gz ]]; then
    gzip -dc "$1"
  else
    cat "$1"
  fi
}

[[ ! -e "${BAM}" ]] && { echo "[ERROR] BAM 파일 없음: ${BAM}" >&2; exit 1; }
[[ ! -e "${REF}" ]] && { echo "[ERROR] REF 파일 없음: ${REF}" >&2; exit 1; }

# 결함 ④ 해결: 심볼릭 링크 실경로 해석 (인덱스가 실파일 옆에만 있는 경우 대응)
BAM="$(resolve_path "${BAM}")"
REF="$(resolve_path "${REF}")"
[[ -n "${SMALL_VCF}" && -e "${SMALL_VCF}" ]] && SMALL_VCF="$(resolve_path "${SMALL_VCF}")"
[[ -n "${SV_VCF}" && -e "${SV_VCF}" ]] && SV_VCF="$(resolve_path "${SV_VCF}")"
[[ -n "${TRF_BED}" && -e "${TRF_BED}" ]] && TRF_BED="$(resolve_path "${TRF_BED}")"
[[ -n "${TRGT_BED}" && -e "${TRGT_BED}" ]] && TRGT_BED="$(resolve_path "${TRGT_BED}")"

WORKDIR="$(mktemp -d -t hifi_bundle_XXXXXX)"
trap 'rm -rf "${WORKDIR}"' EXIT
BUNDLE_DIR="${WORKDIR}/hifi_playbook_bundle"
mkdir -p "${BUNDLE_DIR}"/{ref,upstream}

# BAM 인덱스 확인 (없으면 WORKDIR에 임시 심볼릭 링크 후 인덱싱)
if [[ ! -f "${BAM}.bai" && ! -f "${BAM%.bam}.bai" && ! -f "${BAM}.csi" ]]; then
  echo "[안내] 원본 BAM 옆에 인덱스가 없어 임시 작업폴더에서 인덱스를 생성합니다..."
  ln -s "${BAM}" "${WORKDIR}/input.bam"
  samtools index -@ "${THREADS}" "${WORKDIR}/input.bam"
  BAM="${WORKDIR}/input.bam"
fi

# VCF 인덱스 확인 헬퍼 (없으면 WORKDIR에 임시 심볼릭 링크 후 .csi 인덱스 생성)
ensure_indexed_vcf() {
  local vcf="$1"
  local tag="$2"
  if [[ -f "${vcf}.tbi" || -f "${vcf}.csi" ]]; then
    echo "${vcf}"
  else
    echo "[안내] ${tag} VCF 인덱스가 없어 임시 작업폴더에서 인덱싱합니다..." >&2
    local link_path="${WORKDIR}/${tag}.vcf.gz"
    ln -s "${vcf}" "${link_path}"
    bcftools index -c -@ "${THREADS}" "${link_path}"
    echo "${link_path}"
  fi
}

if command -v bcftools >/dev/null 2>&1; then
  [[ -n "${SMALL_VCF}" && -f "${SMALL_VCF}" ]] && SMALL_VCF="$(ensure_indexed_vcf "${SMALL_VCF}" "small")"
  [[ -n "${SV_VCF}" && -f "${SV_VCF}" ]] && SV_VCF="$(ensure_indexed_vcf "${SV_VCF}" "sv")"
fi

# 결함 ⑤ 해결: 종(사람/마우스 등)에 무관한 표준 염색체 목록 추출 (크기 오름차순)
samtools view -H "${BAM}" \
  | awk -F'\t' '$1=="@SQ" {
      sn=""; ln=0;
      for (i=2; i<=NF; i++) {
        if ($i ~ /^SN:/) sn=substr($i, 4);
        if ($i ~ /^LN:/) ln=substr($i, 4)+0;
      }
      if (sn ~ /^(chr)?[0-9]+$/ && ln >= 40000000) print sn, ln;
    }' \
  | sort -k2,2n > "${WORKDIR}/std_chrs.tsv"

# 표준 상염색체가 40Mb 미만인 소형 유전체일 경우 최장 컨티그 폴백
if [[ ! -s "${WORKDIR}/std_chrs.tsv" ]]; then
  samtools view -H "${BAM}" \
    | awk -F'\t' '$1=="@SQ" {
        sn=""; ln=0;
        for (i=2; i<=NF; i++) {
          if ($i ~ /^SN:/) sn=substr($i, 4);
          if ($i ~ /^LN:/) ln=substr($i, 4)+0;
        }
        if (sn != "" && ln > 0) print sn, ln;
      }' \
    | sort -k2,2nr | head -n 5 > "${WORKDIR}/std_chrs.tsv"
fi

# --region auto 처리: 표준 상염색체 중 실제 100~5000bp PASS SV를 포함한 1Mb 구간 탐색
if [[ "${REGION}" == "auto" ]]; then
  AUTO_FOUND=""
  if [[ -n "${SV_VCF}" && -f "${SV_VCF}" ]] && command -v bcftools >/dev/null 2>&1; then
    while read -r cand_chr cand_len; do
      SV_POS=$(bcftools query -r "${cand_chr}" \
        -i 'FILTER="PASS" && ABS(INFO/SVLEN)>=100 && ABS(INFO/SVLEN)<=5000' \
        -f '%POS\n' "${SV_VCF}" \
        | awk -v cl="${cand_len}" '$1 > 1000000 && $1 < (cl - 1000000) {print $1; exit}' || true)
      if [[ -n "${SV_POS}" ]]; then
        S=$(( (SV_POS - 500000) / 1000 * 1000 ))
        [[ "${S}" -lt 1 ]] && S=1
        E=$(( S + 1000000 ))
        [[ "${E}" -gt "${cand_len}" ]] && E="${cand_len}"
        AUTO_FOUND="${cand_chr}:${S}-${E}"
        echo "[자동 선정] ${cand_chr}:${SV_POS} 구조변이 포함 1Mb 구간 선택 -> ${AUTO_FOUND}"
        break
      fi
    done < "${WORKDIR}/std_chrs.tsv"
  fi

  if [[ -z "${AUTO_FOUND}" ]]; then
    read -r fb_chr fb_len < "${WORKDIR}/std_chrs.tsv"
    if [[ "${fb_len}" -ge 11000000 ]]; then
      AUTO_FOUND="${fb_chr}:10000000-11000000"
    else
      mid=$(( fb_len / 2 ))
      S=$(( mid > 500000 ? mid - 500000 : 1 ))
      E=$(( S + 1000000 ))
      [[ "${E}" -gt "${fb_len}" ]] && E="${fb_len}"
      AUTO_FOUND="${fb_chr}:${S}-${E}"
    fi
    echo "[기본 선정] 표준 염색체 ${AUTO_FOUND} 구간을 선택했습니다."
  fi
  REGION="${AUTO_FOUND}"
fi

REGION="${REGION//,/}"
if [[ ! "${REGION}" =~ ^([^:]+):([0-9]+)-([0-9]+)$ ]]; then
  echo "[ERROR] 잘못된 REGION 형식: ${REGION}" >&2
  exit 1
fi
CHR="${BASH_REMATCH[1]}"
START_1B="${BASH_REMATCH[2]}"
END_1B="${BASH_REMATCH[3]}"
START_0B=$(( START_1B > 0 ? START_1B - 1 : 0 ))

echo "=================================================================="
echo " PacBio Playbook Bundle Packager v2 (비식별화: ${SAMPLE_ALIAS})"
echo " - 추출 구간       : ${REGION}"
echo " - 리드 QNAME 익명화: $([[ "${ANONYMIZE_READS}" -eq 1 ]] && echo "활성화 (read_000001...)" || echo "비활성화")"
echo "=================================================================="

# 1. 단일 염색체 참조서열 추출 및 압축
echo "[1/5] 참조유전체에서 ${CHR} 단일 염색체 추출 및 압축..."
if [[ ! -f "${REF}.fai" ]]; then
  ln -s "${REF}" "${WORKDIR}/ref.fa"
  samtools faidx "${WORKDIR}/ref.fa"
  REF_FOR_FAIDX="${WORKDIR}/ref.fa"
else
  REF_FOR_FAIDX="${REF}"
fi
samtools faidx "${REF_FOR_FAIDX}" "${CHR}" | bgzip -@ "${THREADS}" > "${BUNDLE_DIR}/ref/${CHR}.fa.gz"

# 2. BAM 1Mb 슬라이싱 + @RG 재작성 + @PG 완전 제거(--no-PG) + QNAME 익명화 (결함 ②, ③ 해결)
echo "[2/5] BAM 1Mb 추출 및 비식별화(@RG SM:${SAMPLE_ALIAS}, @PG 제거)..."
samtools view -@ "${THREADS}" -h --no-PG "${BAM}" "${REGION}" \
  | awk -F'\t' -v anon="${ANONYMIZE_READS}" '
      BEGIN { OFS="\t"; n=0 }
      /^@PG/ { next }
      /^@/ { print; next }
      {
        if (anon == 1) {
          if (!($1 in qmap)) qmap[$1] = sprintf("read_%06d", ++n);
          $1 = qmap[$1];
        }
        print;
      }' \
  | samtools addreplacerg \
      --no-PG \
      -w \
      -m overwrite_all \
      -r "@RG\tID:${SAMPLE_ALIAS}\tSM:${SAMPLE_ALIAS}\tPL:PACBIO" \
      -O BAM \
      -o "${BUNDLE_DIR}/upstream/sample_slice.haplotagged.bam" -
samtools index -@ "${THREADS}" "${BUNDLE_DIR}/upstream/sample_slice.haplotagged.bam"

# 3. VCF 슬라이싱 + 샘플 컬럼 & ## 헤더 완전 비식별화 (결함 ① 해결)
sanitize_vcf() {
  local in_vcf="$1"
  local out_vcf="$2"
  local orig_samples
  orig_samples="$(bcftools query -l "${in_vcf}" || true)"

  # ## 헤더 내 원본 샘플명과 절대경로(/mnt/.../, /data.../, /home/.../, /scratch/.../) 치환
  {
    bcftools view --no-version -h "${in_vcf}" | awk -v alias="${SAMPLE_ALIAS}" -v samples="${orig_samples}" '
      BEGIN { n = split(samples, arr, "\n") }
      /^##/ {
        for (i=1; i<=n; i++) {
          if (arr[i] != "") gsub(arr[i], alias);
        }
        gsub(/\/(mnt|data[0-9]*|home|scratch|work|tmp)\/[^ "'\''\t]*/, "/sanitized_path");
        print;
        next;
      }
      { print }
    '
    bcftools view --no-version -H -r "${REGION}" "${in_vcf}"
  } | bcftools reheader -s "${WORKDIR}/sample_name.txt" \
    | bgzip -@ "${THREADS}" > "${out_vcf}"
  bcftools index -t "${out_vcf}"
}

if command -v bcftools >/dev/null 2>&1; then
  printf "%s\n" "${SAMPLE_ALIAS}" > "${WORKDIR}/sample_name.txt"

  if [[ -n "${SMALL_VCF}" && -f "${SMALL_VCF}" ]]; then
    echo "[3/5] Small Variant VCF 추출 및 ## 헤더/샘플명 비식별화..."
    sanitize_vcf "${SMALL_VCF}" "${BUNDLE_DIR}/upstream/sample_slice.small_var.vcf.gz"
  fi

  if [[ -n "${SV_VCF}" && -f "${SV_VCF}" ]]; then
    echo "[3/5] SV VCF 추출 및 ## 헤더/샘플명 비식별화..."
    sanitize_vcf "${SV_VCF}" "${BUNDLE_DIR}/upstream/sample_slice.sv.vcf.gz"
  fi
fi

# 4. TRF / TRGT 반복서열 BED 슬라이싱 (.bed 및 .bed.gz 모두 지원 — 결함 ⑥ 해결)
if [[ -n "${TRF_BED}" && -f "${TRF_BED}" ]]; then
  echo "[4/5] TRF BED 구간 추출..."
  cat_maybe_gz "${TRF_BED}" \
    | awk -v c="${CHR}" -v s="${START_0B}" -v e="${END_1B}" \
      'BEGIN{OFS="\t"} !/^#/ && $1==c && $3>s && $2<e {print}' \
    > "${BUNDLE_DIR}/ref/trf.region.bed"
fi

if [[ -n "${TRGT_BED}" && -f "${TRGT_BED}" ]]; then
  echo "[4/5] TRGT 카탈로그 BED 구간 추출..."
  cat_maybe_gz "${TRGT_BED}" \
    | awk -v c="${CHR}" -v s="${START_0B}" -v e="${END_1B}" \
      'BEGIN{OFS="\t"} !/^#/ && $1==c && $3>s && $2<e {print}' \
    > "${BUNDLE_DIR}/ref/trgt_catalog.region.bed"
fi

# 5. 메타데이터, 도구 버전 기록 및 SHA256 체크섬 생성
cat <<EOF > "${BUNDLE_DIR}/bundle_meta.env"
BUNDLE_SAMPLE_ID="${SAMPLE_ALIAS}"
BUNDLE_REGION="${REGION}"
BUNDLE_CHR="${CHR}"
EOF

{
  echo "# Server Tool Versions ($(date -u +"%Y-%m-%dT%H:%M:%SZ"))"
  for tool in samtools bcftools minimap2 pbmm2 pbsv sawfish hiphase aligned_bam_to_cpg_scores trgt paraphase hifiasm; do
    if command -v "${tool}" >/dev/null 2>&1; then
      ver=$("${tool}" --version 2>&1 | head -n 1 || true)
      echo "${tool}: ${ver}"
    else
      echo "${tool}: not_in_current_path"
    fi
  done
} > "${BUNDLE_DIR}/server_versions.txt"

(
  cd "${BUNDLE_DIR}"
  if command -v sha256sum >/dev/null 2>&1; then
    find . -type f ! -name "SHA256SUMS" -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS
  fi
)

echo "[5/5] 압축 아카이브 생성 -> ${OUT_TAR}"
tar -C "${WORKDIR}" -czf "${OUT_TAR}" hifi_playbook_bundle
BUNDLE_SIZE=$(du -sh "${OUT_TAR}" | cut -f1)

echo ""
echo "=================================================================="
echo " 번들 생성 완료: ${OUT_TAR} (크기: ${BUNDLE_SIZE})"
echo " 아래 명령어로 laptop 노드에 전송하세요:"
echo ""
echo "   passbox setup --json"
echo "   passbox send --to laptop --intent dataset --note \"HiFi 1Mb bundle (${REGION})\" \"${OUT_TAR}\""
echo "=================================================================="
