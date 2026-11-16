# 1. 设置 R 脚本路径
SCRIPT="scripts/OASIS/03_all_knockoff.R"

# 2. 创建日志目录
mkdir -p logs/OASIS_adaknockoff

# 3. 限制每个 R 进程内部的线程数
export SCRIPT
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# 4. 并行运行 120 个任务
for id in {1..12}; do
    for b in {1..10}; do
        echo "$id $b"
    done
done | xargs -n 2 -P 12 bash -c '
    id="$1"
    b="$2"

    printf -v id2 "%02d" "$id"
    printf -v b2 "%02d" "$b"

    log="logs/OASIS_adaknockoff/run${id2}_${b2}.log"

    echo "Starting: id=$id, b=$b"

    if Rscript "$SCRIPT" "$id" "$b" > "$log" 2>&1; then
        echo "Finished: id=$id, b=$b"
    else
        echo "FAILED: id=$id, b=$b (see $log)"
        exit 1
    fi
' _