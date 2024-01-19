env_path=$(conda info --envs | grep -Po '(?:=\*)?pytket\K.*' | sed 's: ::g' | sed 's:^*::')
# TODO test 
ln -s ../myQC $env_path/lib/python3.8/site-packages/myQC