PREFIX="./sensitivity"

for fos in $(seq 0.9 0.05 1.8); do
  p="$PREFIX/run_$fos"
  mkdir -p "$p"
  cp slope.yaml "$p"
  sed "s/^FOS.*/FOS = $fos/" clivus.toml > "$p"/clivus.toml
  cd "$p"
  clivus search
  cd -
done
