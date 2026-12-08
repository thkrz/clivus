_clivus() {
	local cur prev cmd
	COMPREPLY=()
	cur=${COMP_WORDS[COMP_CWORD]}
	prev=${COMP_WORDS[COMP_CWORD-1]}

	local i
	for ((i = 1; i < COMP_CWORD; i++)); do
		case ${COMP_WORDS[i]} in
		area|clean|extract|flip|gate|new|search|show|test)
			cmd=${COMP_WORDS[i]}
			break
			;;
		esac
	done

	case $prev in
	-c|--config|--raster|--out|SLOPE|DIRECTORY|CONSTRAINTS|RESULTS|FILE)
		COMPREPLY=($(compgen -f -- "$cur"))
		return
		;;
	-o|--option|-b|--below|--label|-d|--delta|-t|--tol)
		return
		;;
	esac

	if [[ -z $cmd ]]; then
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help -c --config -o --option' -- "$cur"))
		else
			COMPREPLY=($(compgen -W 'area clean extract flip gate new search show test' -- "$cur"))
		fi
		return
	fi

	case $cmd in
	area)
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help' -- "$cur"))
		else
			COMPREPLY=($(compgen -f -- "$cur"))
		fi
		;;
	clean)
		COMPREPLY=($(compgen -W '-h --help' -- "$cur"))
		;;
	extract)
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help' -- "$cur"))
		fi
		;;
	flip)
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help -i --in-place' -- "$cur"))
		else
			COMPREPLY=($(compgen -f -- "$cur"))
		fi
		;;
	gate)
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help -t --tol --out' -- "$cur"))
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
			COMPREPLY=($(compgen -W '-h --help --overwrite' -- "$cur"))
		else
			COMPREPLY=($(compgen -f -- "$cur"))
		fi
		;;
	show)
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help -b --below --label --raster --out' -- "$cur"))
		else
			COMPREPLY=($(compgen -f -- "$cur"))
		fi
		;;
	test)
		if [[ $cur == -* ]]; then
			COMPREPLY=($(compgen -W '-h --help -d --delta' -- "$cur"))
		else
			COMPREPLY=($(compgen -f -- "$cur"))
		fi
		;;
	esac
}

complete -F _clivus clivus
