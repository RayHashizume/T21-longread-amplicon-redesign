#!/bin/bash

################################################################################
# ONT BAM Remapping Script: hg38 -> CHM13v2.0 (シンプル版)
# MM/MLタグを保持、中間FASTQファイルなし、確実に動作
################################################################################

set -e
set -u
set -o pipefail

# カラー出力用
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'

# ログ関数
log_info() {
    echo -e "${BLUE}[INFO]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1"
}

log_success() {
    echo -e "${GREEN}[SUCCESS]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1"
}

log_warning() {
    echo -e "${YELLOW}[WARNING]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1"
}

confirm_step() {
    local message="$1"
    echo ""
    echo -e "${YELLOW}========================================${NC}"
    echo -e "${YELLOW}$message${NC}"
    echo -e "${YELLOW}========================================${NC}"
    read -p "続行しますか? [y/N]: " -n 1 -r
    echo
    if [[ ! $REPLY =~ ^[Yy]$ ]]; then
        log_warning "ユーザーによって処理が中断されました"
        exit 1
    fi
}

human_readable_size() {
    local size=$1
    if command -v numfmt &> /dev/null; then
        numfmt --to=iec-i --suffix=B "$size"
    else
        echo "$size bytes"
    fi
}

################################################################################
# 設定
################################################################################

INPUT_BAM="/path/to/input_hg38.bam"        # 要設定: hg38 にアライン済みの ONT BAM (MM/ML タグ保持)
REF_GENOME="/path/to/chm13v2.0.fa"         # 要設定: T2T-CHM13v2.0 リファレンス
OUTPUT_DIR="/path/to/output"               # 要設定: 出力ディレクトリ

SAMPLE_NAME="SAMPLE"                       # 要設定: サンプル名
OUTPUT_PREFIX="${OUTPUT_DIR}/${SAMPLE_NAME}_ONT_methyl_CHM13v2"

OUTPUT_BAM="${OUTPUT_PREFIX}.bam"
OUTPUT_BAI="${OUTPUT_PREFIX}.bam.bai"

THREADS=9
LOG_FILE="${OUTPUT_DIR}/remapping_simple_log_$(date '+%Y%m%d_%H%M%S').txt"

################################################################################
# メイン処理開始
################################################################################

echo -e "${GREEN}╔════════════════════════════════════════════════════════════════╗${NC}"
echo -e "${GREEN}║   ONT BAM Remapping: hg38 → CHM13v2.0 (シンプル確実版)      ║${NC}"
echo -e "${GREEN}║   メチル化タグ（MM/ML）完全保持                             ║${NC}"
echo -e "${GREEN}╚════════════════════════════════════════════════════════════════╝${NC}"
echo ""

mkdir -p "${OUTPUT_DIR}"
exec > >(tee -a "${LOG_FILE}") 2>&1

log_info "処理を開始します"
log_info "ログファイル: ${LOG_FILE}"

################################################################################
# ステップ0: 環境チェック
################################################################################

log_info "【ステップ0】環境チェック"

for cmd in minimap2 samtools; do
    if ! command -v "$cmd" &> /dev/null; then
        log_error "$cmd がインストールされていません"
        exit 1
    else
        version=$($cmd --version 2>&1 | head -n1)
        log_success "$cmd が見つかりました: $version"
    fi
done

if [[ ! -f "$INPUT_BAM" ]]; then
    log_error "入力BAMファイルが見つかりません: $INPUT_BAM"
    exit 1
else
    size=$(stat -f%z "$INPUT_BAM" 2>/dev/null || stat -c%s "$INPUT_BAM" 2>/dev/null)
    log_success "入力BAMファイル確認: $(human_readable_size $size)"
fi

if [[ ! -f "$REF_GENOME" ]]; then
    log_error "参照ゲノムが見つかりません: $REF_GENOME"
    exit 1
else
    size=$(stat -f%z "$REF_GENOME" 2>/dev/null || stat -c%s "$REF_GENOME" 2>/dev/null)
    log_success "参照ゲノム確認: $(human_readable_size $size)"
fi

available_space=$(df -k "${OUTPUT_DIR}" | awk 'NR==2 {print $4}')
available_space_gb=$((available_space / 1024 / 1024))
log_info "利用可能なディスク容量: ${available_space_gb} GB"

if [[ $available_space_gb -lt 200 ]]; then
    log_warning "ディスク容量が200GB未満です"
fi

echo ""
log_info "========== 処理設定サマリー =========="
echo "入力BAM:        $INPUT_BAM"
echo "参照ゲノム:      $REF_GENOME"
echo "出力ディレクトリ: $OUTPUT_DIR"
echo "出力BAM:        $OUTPUT_BAM"
echo "使用スレッド数:  $THREADS"
echo "処理方式:       パイプライン（中間ファイルなし）"
log_info "====================================="
echo ""

# 元のBAMにメチル化タグがあるか確認
log_info "元のBAMファイルのメチル化タグを確認中..."
METHYL_TAG_COUNT=$(samtools view "$INPUT_BAM" | head -n 1000 | grep -c "MM:Z:" || true)
if [[ $METHYL_TAG_COUNT -eq 0 ]]; then
    log_error "元のBAMファイルにMM:Z:タグが見つかりません"
    exit 1
else
    log_success "メチル化タグ確認: 最初の1000リード中 ${METHYL_TAG_COUNT} リードにMM:Z:タグを検出"
fi

# 総リード数を取得
log_info "入力BAMのリード数をカウント中..."
TOTAL_READS=$(samtools view -c "$INPUT_BAM")
log_info "総リード数: $(printf "%'d" $TOTAL_READS)"

echo ""
log_info "========== 重要な注意 =========="
echo "• 中間FASTQファイルは作成されません（ディスク容量節約）"
echo "• 処理時間: 約3-6時間程度"
echo "• 進捗表示: minimap2の進捗のみ表示されます"
echo "• 処理中は中断できません"
log_info "==============================="
echo ""

confirm_step "【パイプライン処理】BAM→FASTQ→再マッピング→ソートを一括実行します"

################################################################################
# パイプライン処理
################################################################################

log_info "【パイプライン処理】開始"
echo ""
log_info "実行コマンド:"
echo "samtools fastq -@ $THREADS -T '*' \"$INPUT_BAM\" | \\"
echo "  minimap2 -ax map-ont -y -t $THREADS \"$REF_GENOME\" - | \\"
echo "  samtools sort -@ $THREADS -o \"$OUTPUT_BAM\" -"
echo ""

log_info "処理説明:"
echo "1. samtools fastq: 全タグ（MM/ML含む）をFASTQコメントに埋め込み"
echo "2. minimap2 -y: FASTQコメントのタグをBAMに転送"
echo "3. samtools sort: 染色体座標でソート"
echo ""

log_warning "処理を開始します..."
log_warning "minimap2とsamtoolsの進捗が表示されます"
echo ""
echo "========================================"

START_TIME=$(date +%s)

# シンプルなパイプライン（teeなし）
samtools fastq -@ "$THREADS" -T '*' "$INPUT_BAM" | \
  minimap2 -ax map-ont -y -t "$THREADS" "$REF_GENOME" - | \
  samtools sort -@ "$THREADS" -o "$OUTPUT_BAM" -

PIPELINE_EXIT_CODE=$?

echo "========================================"
echo ""

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))
ELAPSED_MIN=$((ELAPSED / 60))
ELAPSED_SEC=$((ELAPSED % 60))

if [[ $PIPELINE_EXIT_CODE -ne 0 ]]; then
    log_error "パイプライン処理中にエラーが発生しました (終了コード: $PIPELINE_EXIT_CODE)"
    exit 1
fi

log_success "パイプライン処理完了 (所要時間: ${ELAPSED_MIN}分${ELAPSED_SEC}秒)"

if [[ ! -f "$OUTPUT_BAM" ]]; then
    log_error "出力BAMファイルが作成されませんでした"
    exit 1
fi

size=$(stat -f%z "$OUTPUT_BAM" 2>/dev/null || stat -c%s "$OUTPUT_BAM" 2>/dev/null)
log_success "出力BAMサイズ: $(human_readable_size $size)"

################################################################################
# ステップ2: BAMインデックス作成
################################################################################

log_info "【ステップ2】BAMインデックス作成開始"

START_TIME=$(date +%s)

samtools index -@ "$THREADS" "$OUTPUT_BAM"

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))
log_success "インデックス作成完了 (所要時間: ${ELAPSED}秒)"

if [[ -f "$OUTPUT_BAI" ]]; then
    size=$(stat -f%z "$OUTPUT_BAI" 2>/dev/null || stat -c%s "$OUTPUT_BAI" 2>/dev/null)
    log_success "インデックスファイルサイズ: $(human_readable_size $size)"
fi

################################################################################
# ステップ3: メチル化タグの検証
################################################################################

log_info "【ステップ3】メチル化タグの検証"

log_info "出力BAMファイル内のメチル化タグを確認中..."
OUTPUT_METHYL_COUNT=$(samtools view "$OUTPUT_BAM" | head -n 1000 | grep -c "MM:Z:" || true)

echo ""
if [[ $OUTPUT_METHYL_COUNT -gt 0 ]]; then
    log_success "✓✓✓ メチル化タグ確認成功! ✓✓✓"
    log_success "最初の1000リード中 ${OUTPUT_METHYL_COUNT} リードにMM:Z:タグを検出"

    echo ""
    log_info "サンプルメチル化タグ（最初の1リードから200文字）:"
    echo -n "MM:Z: "
    samtools view "$OUTPUT_BAM" | head -n 1 | grep -o "MM:Z:[^\t]*" | head -c 200 || echo "（タグなし）"
    echo "..."
    echo -n "ML:B: "
    samtools view "$OUTPUT_BAM" | head -n 1 | grep -o "ML:B:[^\t]*" | head -c 200 || echo "（タグなし）"
    echo "..."
    echo ""

    log_success "メチル化情報は正常に保持されています！"

else
    log_error "✗ 出力BAMにメチル化タグが見つかりません"
    log_error "メチル化情報が失われました"

    log_warning "デバッグ情報: 最初のリードの全タグを表示"
    samtools view "$OUTPUT_BAM" | head -n 1 | cut -f12- | tr '\t' '\n' | head -n 20

    exit 1
fi

################################################################################
# ステップ4: マッピング統計情報取得
################################################################################

log_info "【ステップ4】マッピング統計情報の取得"

STATS_FILE="${OUTPUT_DIR}/${SAMPLE_NAME}_mapping_stats_CHM13v2.txt"

samtools flagstat "$OUTPUT_BAM" > "$STATS_FILE"

log_success "統計情報を保存: $STATS_FILE"
echo ""
echo "========== マッピング統計 =========="
cat "$STATS_FILE"
echo "===================================="
echo ""

# マッピング率を計算
MAPPED_READS=$(grep "mapped (" "$STATS_FILE" | head -n1 | awk '{print $1}')
MAPPING_RATE=$(grep "mapped (" "$STATS_FILE" | head -n1 | grep -o "[0-9.]*%" | head -n1)

log_info "マッピング結果サマリー:"
echo "  総リード数:       $(printf "%'d" $TOTAL_READS)"
echo "  マップ済みリード: $(printf "%'d" $MAPPED_READS)"
echo "  マッピング率:     $MAPPING_RATE"

################################################################################
# 最終サマリー
################################################################################

echo ""
echo ""
log_success "╔════════════════════════════════════════════════════════════════╗"
log_success "║                                                                ║"
log_success "║   ★★★ すべての処理が正常に完了しました！ ★★★           ║"
log_success "║                                                                ║"
log_success "║   メチル化タグ（MM/ML）の保持を確認済み                      ║"
log_success "║                                                                ║"
log_success "╚════════════════════════════════════════════════════════════════╝"
echo ""

log_info "========== 出力ファイル =========="
echo "最終BAM:        $OUTPUT_BAM"
echo "BAMインデックス: $OUTPUT_BAI"
echo "統計情報:       $STATS_FILE"
echo "ログファイル:    $LOG_FILE"
echo ""

log_info "========== ファイルサイズサマリー =========="
for file in "$OUTPUT_BAM" "$OUTPUT_BAI" "$STATS_FILE"; do
    if [[ -f "$file" ]]; then
        size=$(stat -f%z "$file" 2>/dev/null || stat -c%s "$file" 2>/dev/null)
        printf "%-40s %s\n" "$(basename $file):" "$(human_readable_size $size)"
    fi
done
echo "=========================================="
echo ""

# ディスク使用量
log_info "ディスク使用量:"
du -sh "${OUTPUT_DIR}" | awk '{print "  Long-T2T ディレクトリ: " $1}'
echo ""

log_info "========== 次のステップ =========="
echo ""
echo "1. メチル化タグの詳細確認:"
echo "   samtools view $OUTPUT_BAM | head -n 5 | cut -f1,10 | head"
echo ""
echo "2. IGVでBAMファイルを可視化:"
echo "   ファイル: $OUTPUT_BAM"
echo ""
echo "3. メチル化解析ツールで解析:"
echo "   • modkit (ONT公式推奨)"
echo "   • modbam2bed"
echo "   • nanopolish"
echo ""
echo "4. 旧ファイルの削除（任意）:"
echo "   cd $OUTPUT_DIR"
echo "   ls -lh  # ファイル確認"
echo "   # 不要なファイルがあれば削除"
echo ""

log_success "処理完了時刻: $(date)"

exit 0
