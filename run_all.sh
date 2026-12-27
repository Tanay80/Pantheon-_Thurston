export OMP_NUM_THREADS=1
for g in rh2s2 solv; do
  (cd $g && mpirun -n 16 cobaya-run -f ${g}_pplus.yaml > log_chain.txt 2>&1)
done
for g in rh2s2 solv; do
  (cd $g && python null_tests.py ${g}_pplus mock 64 16 > log_mock.txt 2>&1)
  (cd $g && python null_tests.py ${g}_pplus_zcmb real 1)
done
echo ALL DONE
