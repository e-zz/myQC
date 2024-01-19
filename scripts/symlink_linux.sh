env_path=$(conda info --envs | grep -Po '(?:=\*)?pytket\K.*' | sed 's: ::g' | sed 's:^*::')
# TODO test the script on linux
# TODO test with folder myQC already existing
target_path=$env_path/lib/python3.8/site-packages/myQC
if [ -e "$target_path" ]; then
    read -p "myQC already exists at $target_path. Do you want to delete it? (yes/no) " answer
    if [ "$answer" = "yes" ]; then
        rm -r $target_path
        ln -s ../myQC $target_path
    else
        echo "Skipping."
    fi
else
    ln -s ../myQC $target_path
fi