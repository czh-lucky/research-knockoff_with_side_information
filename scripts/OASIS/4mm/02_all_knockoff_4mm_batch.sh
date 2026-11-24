
#!/bin/bash

# 1. 设置 R 脚本路径
SCRIPT="scripts/OASIS/4mm/02_all_knockoff_4mm.R"

# 2. 创建日志目录
mkdir -p logs/OASIS_adaknockoff_4mm

# 3. 限制每个 R 进程内部的线程数
export SCRIPT
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# 4. 并行运行 160 个任务，最多 16 个进程
for id in {1..16}; do
    for b in {1..10}; do
        echo "$id $b"
    done
done | xargs -n 2 -P 16 bash -c '
    id="$1"
    b="$2"

    printf -v id2 "%02d" "$id"
    printf -v b2 "%02d" "$b"

    log="logs/OASIS_adaknockoff_4mm/run${id2}_${b2}.log"

    echo "Starting: id=$id, b=$b"

    if Rscript "$SCRIPT" "$id" "$b" > "$log" 2>&1; then
        echo "Finished: id=$id, b=$b"
    else
        echo "FAILED: id=$id, b=$b (see $log)"
        exit 1
    fi
' _

if [ $? -eq 0 ]; then
    echo "All 160 simulations completed successfully!"
else
    echo "Some simulations failed. Please check the logs."
fi
