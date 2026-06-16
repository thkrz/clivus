slope=svp28/chicago.yaml
skel=svp28/clivus.toml
for fos in $(seq 0 8); do
  for n in $(seq 4 2 8); do
    d=tests/t_1.${fos}_$n
    mkdir -p "$d"
    sed -e "/^FOS/cFOS = 1.$fos" \
      -e "/^control_points/ccontrol_points = $n" \
      $skel > $d/clivus.toml
    cp $slope $d/
    cd $d
    clivus search
    cd -
  done
done
