_clivus() {
	local cur prev cmd
	COMPREPLY=()
	cur=${COMP_WORDS[COMP_CWORD]}
	prev=${COMP_WORDS[COMP_CWORD-1]}

	local i
	for ((i = 1; i < COMP_CWORD; i++)); do
		case ${COMP_WORDS[i]} in
		clean|extract|flip|new|search|show|test)
			cmd=${COMP_WORDS[i]}
			break
			;;
		esac
	done

	case $prev in
	-c|--config|-o|--out|--raster|-m|--match|SLOPE|DIRECTORY|CONSTRAINTS|RESULTS|FILE)
		COMPREPLY=($(compgen -f -- "$cur"))
		return
		;;
	-b|--below|-d|--delta|--label|-t|--tags)
		return
		;;
	esac

	if [[ -z $cmd ]]; then
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help -c --config' -- "$cur"))
		else
			COMPREPLY=($(compgen -W 'clean extract flip new search show test' -- "$cur"))
		fi
		return
	fi

	case $cmd in
	clean)
		COMPREPLY=($(compgen -W '-h --help' -- "$cur"))
		;;
	extract)
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help -c --config' -- "$cur"))
		fi
		;;
	flip)
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help -i --in-place' -- "$cur"))
		else
			COMPREPLY=($(compgen -f -- "$cur"))
		fi
		;;
	new)
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help' -- "$cur"))
		else
			COMPREPLY=($(compgen -d -- "$cur"))
		fi
		;;
	search)
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help -c --config --overwrite' -- "$cur"))
		else
			COMPREPLY=($(compgen -f -- "$cur"))
		fi
		;;
	show)
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help -c --config -b --below --label --raster -o --out -t --tags' -- "$cur"))
		else
			COMPREPLY=($(compgen -f -- "$cur"))
		fi
		;;
	test)
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help -c --config -d --delta -m --match -t --tags' -- "$cur"))
		else
			COMPREPLY=($(compgen -f -- "$cur"))
		fi
		;;
	esac
}

complete -F _clivus clivus
