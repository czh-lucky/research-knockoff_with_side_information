
#!/bin/bash

# 1. 设置 R 脚本路径
SCRIPT="scripts/OASIS/4mm/MMSE_over_60/MMSE_knockoff_4mm_over_60.R"

# 2. 创建日志目录
mkdir -p logs/OASIS_MMSE_4mm_over_60

# 3. 限制每个 R 进程内部的线程数
export SCRIPT
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# 4. 并行运行 100 个任务，最多 10 个进程
for b in {1..100}; do
    echo "$b"
done | xargs -n 1 -P 10 bash -c '
    b="$1"

    printf -v b3 "%03d" "$b"

    log="logs/OASIS_MMSE_4mm_over_60/run${b3}.log"

    echo "Starting: b=$b"

    if Rscript "$SCRIPT" "$b" > "$log" 2>&1; then
        echo "Finished: b=$b"
    else
        echo "FAILED: b=$b (see $log)"
        exit 1
    fi
' _

if [ $? -eq 0 ]; then
    echo "All 100 experiments completed successfully!"
else
    echo "Some experiments failed. Please check the logs."
fi
