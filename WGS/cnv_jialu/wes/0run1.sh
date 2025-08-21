cat wes1.list | while read i
do
sh ./map2.sh /cluster/home/haojie/data/mi/WES/${i}
done 
