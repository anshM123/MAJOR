# continuation: $1=n $2=start file $3=tag
n=$1; f=$2; tag=$3
for tau in 0.02 0.005 0.001 0.0002; do
  python3 -I search.py $n 2 1 1 4000 $f softratio $tau best_$tag.npy | head -1 | cut -c1-130
  f=best_$tag.npy
done
