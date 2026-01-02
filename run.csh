#!/bin/csh
#
echo "Running test"
fpm test >& out.log
#
foreach file ( `ls -1 Out` )
    echo "Differences for $file  --  means will change."
    diff -iEbwBy --width=164 --strip-trailing-cr --suppress-common-lines $file Out/$file
    echo "End Differences"
    rm $file
    echo
end
#
