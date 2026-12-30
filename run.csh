#!/bin/csh
#
set comp = "${1}"
set opt  = "${2}"
if ( $comp == "" ) then
    echo "compiler is blank"
    exit
endif
if ( $opt  == "" ) then
    echo "optimize is blank"
    exit
endif
#
echo "Running test"
rm out.log    >& /dev/null
rm timing.out >& /dev/null
fpm test      >& out.log
#
foreach file ( `ls -1 Out` )
    echo "Differences for $file  --  means/times will change."
    diff -iEbwBy --width=164 --strip-trailing-cr --suppress-common-lines $file Out/$file
    echo "End Differences"
    mv $file ${comp}_${opt}_${file}
    echo
end
#
