#!/usr/bin/env bash
# ==============================================================================
# make_sandbox.sh
# 실제 완료된 PacBio HiFi WGS 분석 생성물(BAM, VCF)에서 지정한 1Mb 구간만 추출·가공하여
# 각 실습 단계로 즉시 진입할 수 있는 '체크포인트 샌드박스'를 구축합니다.
#
# 사용법:
#   bash scripts/make_sandbox.sh [REGION] [SANDBOX_DIR]
# 예시:
#   bash scripts/make_sandbox.sh
#   bash scripts/make_sandbox.sh chr17:43000000-44000000 ~/hifi_sandbox/brca1_1mb
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
ENV_FILE="${REPO_ROOT}/config/practice.env"

if [[ ! -f "${ENV_FILE}" ]]; then
  echo "[ERROR] 설정 파일이 없습니다: ${ENV_FILE}" >&2
  echo "  먼저 템플릿을 복사해 서버 경로를 지정하세요:" >&2
  echo "  cp config/practice.env.example config/practice.env" >&2
  exit 1
fi

# shellcheck disable=SC1090
source "${ENV_FILE}"

# 명령줄 인자가 주어지면 practice.env 설정보다 우선 적용
REGION="${1:-${REGION}}"
SANDBOX_DIR="${2:-${SANDBOX_DIR}}"
THREADS="${THREADS:-4}"

# 쉼표 제거 (예: chr1:10,000,000-11,000,000 -> chr1:10000000-11000000)
REGION="${REGION//,/}"

if [[ ! "${REGION}" =~ ^([^:]+):([0-9]+)-([0-9]+)$ ]]; then
  echo "[ERROR] REGION 형식이 올바르지 않습니다: ${REGION} (예: chr1:10000000-11000000)" >&2
  exit 1
fi
CHR="${BASH_REMATCH[1]}"
START_1BASED="${BASH_REMATCH[2]}"
END_1BASED="${BASH_REMATCH[3]}"
START_0BASED=$(( START_1BASED > 0 ? START_1BASED - 1 : 0 ))

# 필수 도구 및 원본 BAM 점검
for cmd in samtools bgzip awk; do
  if ! command -v "${cmd}" >/dev/null 2>&1; then
    echo "[ERROR] 필수 명령어를 찾을 수 없습니다: ${cmd}" >&2
    exit 1
  fi
done

if [[ ! -f "${PROD_BAM}" ]]; then
  echo "[ERROR] 원본 BAM 파일을 찾을 수 없습니다: ${PROD_BAM}" >&2
  echo "  config/practice.env의 PROD_BAM 경로를 확인하세요." >&2
  exit 1
fi

if [[ ! -f "${PROD_BAM}.bai" && ! -f "${PROD_BAM%.bam}.bai" && ! -f "${PROD_BAM}.csi" ]]; then
  echo "[ERROR] 원본 BAM 인덱스(.bai/.csi)가 없습니다: ${PROD_BAM}" >&2
  exit 1
fi

echo "=================================================================="
echo " PacBio HiFi Sandbox Slicer"
echo " - 원본 BAM : ${PROD_BAM} (읽기 전용 참조)"
echo " - 추출 구간: ${REGION}"
echo " - 출력 경로: ${SANDBOX_DIR}"
echo "=================================================================="

mkdir -p "${SANDBOX_DIR}"/{checkpoints,truth,resources,work}

# 0. 구간 BED, 좌표 오프셋 메타데이터, 1Mb 참조서열 슬라이스 및 반복서열 BED 생성
printf "%s\t%s\t%s\n" "${CHR}" "${START_0BASED}" "${END_1BASED}" > "${SANDBOX_DIR}/resources/region.bed"
cat <<EOF > "${SANDBOX_DIR}/resources/region_meta.env"
export REGION_CHR="${CHR}"
export REGION_START_1BASED="${START_1BASED}"
export REGION_END_1BASED="${END_1BASED}"
export REGION_OFFSET="$(( START_1BASED - 1 ))"
EOF

if [[ -n "${REF_FA:-}" && -f "${REF_FA}" ]]; then
  echo "[0/5] 어셈블리 고속 비교용 1Mb 참조서열 추출 -> resources/ref_region.fa"
  samtools faidx "${REF_FA}" "${REGION}" > "${SANDBOX_DIR}/resources/ref_region.fa"
  samtools faidx "${SANDBOX_DIR}/resources/ref_region.fa"
fi

if [[ -n "${TRF_BED:-}" && -f "${TRF_BED}" ]]; then
  echo "[0/5] pbsv용 TRF 반복서열 BED 구간 슬라이싱..."
  awk -v c="${CHR}" -v s="${START_0BASED}" -v e="${END_1BASED}" \
    'BEGIN{OFS="\t"} !/^#/ && $1==c && $3>s && $2<e {print}' \
    "${TRF_BED}" > "${SANDBOX_DIR}/resources/trf.mini.bed"
fi

if [[ -n "${TRGT_CATALOG_BED:-}" && -f "${TRGT_CATALOG_BED}" ]]; then
  echo "[0/5] TRGT용 탄뎀 리피트 카탈로그 구간 슬라이싱..."
  # TRGT는 4열(chrom start end ID=..;MOTIFS=..;STRUC=..) 형식만 허용하므로,
  # 6열 카탈로그(chrom start end id motifs struc)는 4열로 변환합니다.
  awk -v c="${CHR}" -v s="${START_0BASED}" -v e="${END_1BASED}" \
    'BEGIN{OFS="\t"} !/^#/ && $1==c && $3>s && $2<e {
       if (NF >= 6) print $1, $2, $3, "ID=" $4 ";MOTIFS=" $5 ";STRUC=" $6
       else print
     }' \
    "${TRGT_CATALOG_BED}" > "${SANDBOX_DIR}/resources/trgt_repeats.mini.bed"
fi

# 1. 실전 BAM 슬라이스 보관 (정답지 및 05번 메틸화/TRGT 즉시 입력용)
echo "[1/5] 실전 BAM 구간 추출 -> truth/prod_haplotagged.bam"
#    REF_FA가 일부 염색체만 담고 있으면(예: chr2.fa) BAM 헤더의 @SQ와 리드의 SA(split read) 태그도
#    그 염색체로 줄여야 sawfish/pbsv/trgt가 "BAM과 참조서열의 염색체 불일치" 에러 없이 동작합니다.
if [[ -n "${REF_FA:-}" && -f "${REF_FA}.fai" ]]; then
  samtools view -@ "${THREADS}" -h "${PROD_BAM}" "${REGION}" \
    | awk -F'\t' -v OFS='\t' -v fai="${REF_FA}.fai" '
        BEGIN { while ((getline l < fai) > 0) { split(l, f, "\t"); keep[f[1]] = 1 } }
        /^@SQ/ { for (i = 2; i <= NF; i++) if ($i ~ /^SN:/) sn = substr($i, 4); if (!(sn in keep)) next }
        /^@/   { print; next }
        {
          # SA:Z:chr,pos,strand,CIGAR,mapQ,NM;... 중 참조서열에 없는 염색체 항목 제거
          for (i = 12; i <= NF; i++) {
            if ($i !~ /^SA:Z:/) continue
            n = split(substr($i, 6), sa, ";"); kept = ""
            for (j = 1; j <= n; j++) { if (sa[j] == "") continue; split(sa[j], p, ","); if (p[1] in keep) kept = kept sa[j] ";" }
            if (kept == "") { for (k = i; k < NF; k++) $k = $(k + 1); NF--; i-- } else $i = "SA:Z:" kept
          }
          print
        }' \
    | samtools view -@ "${THREADS}" -b -o "${SANDBOX_DIR}/truth/prod_haplotagged.bam" -
else
  samtools view -@ "${THREADS}" -bh "${PROD_BAM}" "${REGION}" \
    > "${SANDBOX_DIR}/truth/prod_haplotagged.bam"
fi
samtools index -@ "${THREADS}" "${SANDBOX_DIR}/truth/prod_haplotagged.bam"
samtools flagstat "${SANDBOX_DIR}/truth/prod_haplotagged.bam" \
  > "${SANDBOX_DIR}/truth/prod_flagstat.txt"

# 2. pbmm2 직후 상태의 깨끗한 정렬 BAM 생성 (HP/PS 페이징 태그만 제거)
echo "[2/5] 페이징 태그(HP/PS) 제거 -> checkpoints/01_aligned.clean.bam"
samtools view -@ "${THREADS}" -bh -x HP -x PS \
  "${SANDBOX_DIR}/truth/prod_haplotagged.bam" \
  > "${SANDBOX_DIR}/checkpoints/01_aligned.clean.bam"
samtools index -@ "${THREADS}" "${SANDBOX_DIR}/checkpoints/01_aligned.clean.bam"

# 3. 정렬 전 Revio uBAM 및 FASTQ 복원
#    - 보조/이차 정렬(-F 0x900) 제거로 중복 리드 원천 방지
#    - MM/ML(5mC 메틸화), rq, zm, @RG 보존
echo "[3/5] 정렬 전 원본 상태 복원 -> checkpoints/00_raw.hifi.ubam & .fastq.gz"
if samtools --help | grep -qw "reset"; then
  # samtools >= 1.17: 역상보 서열 복원 + 보조정렬 폐기 + 정렬태그 제거 + MM/ML/@RG 유지
  # '.ubam'은 samtools가 모르는 확장자라 -O bam이 없으면 SAM 텍스트로 저장됨에 주의
  samtools reset -@ "${THREADS}" --no-PG -x HP,PS -O bam \
    -o "${SANDBOX_DIR}/checkpoints/00_raw.hifi.ubam" \
    "${SANDBOX_DIR}/truth/prod_haplotagged.bam"
else
  # 구버전 samtools 호환 폴백: 주 정렬만 추출해 보관
  echo "  [참고] samtools reset 미지원 버전 감지 -> 주 정렬(-F 0x900) 추출 방식으로 대체합니다."
  samtools view -@ "${THREADS}" -bh -F 0x900 -x HP -x PS -x SA -x NM -x MD \
    "${SANDBOX_DIR}/truth/prod_haplotagged.bam" \
    > "${SANDBOX_DIR}/checkpoints/00_raw.hifi.ubam"
fi

samtools view -u -F 0x900 "${SANDBOX_DIR}/truth/prod_haplotagged.bam" \
  | samtools fastq -T MM,ML,rq,zm - \
  | bgzip -@ "${THREADS}" > "${SANDBOX_DIR}/checkpoints/00_raw.hifi.fastq.gz"

# 4. Small Variant VCF (DeepVariant 중간/최종 생성물 슬라이싱 + Unphasing)
if command -v bcftools >/dev/null 2>&1; then
  if [[ -n "${PROD_SMALL_VCF:-}" && -f "${PROD_SMALL_VCF}" ]]; then
    echo "[4/5] DeepVariant VCF 슬라이싱 & 역페이징 -> checkpoints/02_small_var.unphased.vcf.gz"
    bcftools view -r "${REGION}" -Oz -o "${SANDBOX_DIR}/truth/prod_small_var.vcf.gz" "${PROD_SMALL_VCF}"
    bcftools index -t "${SANDBOX_DIR}/truth/prod_small_var.vcf.gz"

    # HiPhase 실습 입력을 위해 PS 태그를 지우고 GT의 '|'를 '/'로 되돌림
    bcftools annotate -x FORMAT/PS "${SANDBOX_DIR}/truth/prod_small_var.vcf.gz" \
      | awk 'BEGIN{OFS="\t"} /^#/{print; next} {gsub(/\|/, "/", $10); print}' \
      | bgzip -@ "${THREADS}" > "${SANDBOX_DIR}/checkpoints/02_small_var.unphased.vcf.gz"
    bcftools index -t "${SANDBOX_DIR}/checkpoints/02_small_var.unphased.vcf.gz"
  elif [[ -n "${REF_FA:-}" && -f "${REF_FA}" ]]; then
    echo "[4/5] PROD_SMALL_VCF 미지정 -> bcftools(-X pacbio-ccs)로 대체 체크포인트 VCF 생성"
    bcftools mpileup -X pacbio-ccs -Ou -f "${REF_FA}" -r "${REGION}" \
      "${SANDBOX_DIR}/checkpoints/01_aligned.clean.bam" \
      | bcftools call -mv -Oz -o "${SANDBOX_DIR}/checkpoints/02_small_var.unphased.vcf.gz"
    bcftools index -t "${SANDBOX_DIR}/checkpoints/02_small_var.unphased.vcf.gz"
  else
    echo "[4/5] [건너뜀] PROD_SMALL_VCF가 지정되지 않았습니다."
  fi

  # 5. SV VCF (sawfish 또는 pbsv 생성물 슬라이싱 + Unphasing)
  if [[ -n "${PROD_SV_VCF:-}" && -f "${PROD_SV_VCF}" ]]; then
    echo "[5/5] SV VCF 슬라이싱 & 역페이징 -> checkpoints/03_sv.unphased.vcf.gz"
    bcftools view -r "${REGION}" -Oz -o "${SANDBOX_DIR}/truth/prod_sv.vcf.gz" "${PROD_SV_VCF}"
    bcftools index -t "${SANDBOX_DIR}/truth/prod_sv.vcf.gz"

    bcftools annotate -x FORMAT/PS "${SANDBOX_DIR}/truth/prod_sv.vcf.gz" \
      | awk 'BEGIN{OFS="\t"} /^#/{print; next} {gsub(/\|/, "/", $10); print}' \
      | bgzip -@ "${THREADS}" > "${SANDBOX_DIR}/checkpoints/03_sv.unphased.vcf.gz"
    bcftools index -t "${SANDBOX_DIR}/checkpoints/03_sv.unphased.vcf.gz"
  else
    echo "[5/5] [건너뜀] PROD_SV_VCF가 지정되지 않았습니다 (04번 노트북에서 직접 생성 가능)."
  fi
else
  echo "[4-5/5] [건너뜀] bcftools를 찾을 수 없어 VCF 슬라이싱을 생략합니다."
fi

# 생성 결과 요약 리포트
READ_COUNT=$(samtools view -c "${SANDBOX_DIR}/checkpoints/00_raw.hifi.ubam")
MM_COUNT=$(samtools view "${SANDBOX_DIR}/checkpoints/00_raw.hifi.ubam" | head -n 50 | grep -c "MM:Z:" || true)
RG_LINE=$(samtools view -H "${SANDBOX_DIR}/checkpoints/01_aligned.clean.bam" | grep "^@RG" | head -n 1 || true)
TOTAL_SIZE=$(du -sh "${SANDBOX_DIR}" | cut -f1)

echo ""
echo "=================================================================="
echo " 샌드박스 구축 완료! (총 용량: ${TOTAL_SIZE})"
echo " - 추출된 주 리드(Primary/uBAM) 수 : ${READ_COUNT} 개"
echo " - 메틸화 태그(MM:Z:) 확인(상위50): ${MM_COUNT} / 50 리드"
echo " - Read Group (@RG) 헤더          : ${RG_LINE:-없음 (주의: @RG 필요)}"
echo "=================================================================="
ls -lh "${SANDBOX_DIR}/checkpoints" "${SANDBOX_DIR}/truth"
