for th in "0.0 0.0" "0.3 0.0" "0.3 0.3" "0.785 0.0" "0.785 0.785" "1.2 0.4" "1.5708 0.0" "1.5708 0.785" "1.5708 1.5708" "1.0 1.0"; do
  timeout 400 python3 -I adv_geom.py $th 6 1 geom
done
for th in "0.3 0.0" "0.785 0.785" "1.5708 0.0" "1.5708 1.5708" "1.0 0.5"; do
  timeout 400 python3 -I adv_geom.py $th 6 2 exc
done
