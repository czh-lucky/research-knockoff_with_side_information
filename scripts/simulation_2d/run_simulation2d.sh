#!/bin/bash
# 1. 设置 R 脚本路径
SCRIPT="scripts/simulation_2d/simulation2d.R"

# 2. 创建日志目录
mkdir -p logs/simulation2d

# 3. 限制每个 R 进程内部的线程数
export SCRIPT
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# 4. 并行运行 160 个任务，使用 10 个核
for id in {28..32}; do
    for b in {1..10}; do
        echo "$b $id"
    done
done | xargs -n 2 -P 10 bash -c '
    b="$1"
    id="$2"

    printf -v id2 "%02d" "$id"
    printf -v b2 "%02d" "$b"

    log="logs/simulation2d/simulation_id_${id2}_b_${b2}.log"

    echo "Starting: id=$id, ParamsRowIndex=$b"

    if Rscript "$SCRIPT" "$b" "$id" > "$log" 2>&1; then
        echo "Finished: id=$id, ParamsRowIndex=$b"
    else
        echo "FAILED: id=$id, ParamsRowIndex=$b (see $log)"
        exit 1
    fi
' _

if [ $? -eq 0 ]; then
    echo "All 160 simulations completed successfully!"
else
    echo "Some simulations failed. Please check the logs."
fi