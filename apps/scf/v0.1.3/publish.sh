#!/bin/sh
# Puts the app into a website, to publish it from there:
#   sh publish.sh ../website/apps/scf
# All files but index.html go into a folder with the name of the version, which is the one on the page.
# Browsers keep files for some minutes: with other addresses for each version, they never mix two of them.
# The version that was there stays until the next one, for pages that are still open.
set -e
[ -n "$1" ] && grep -qs 'id="qc-viewer"' "$1/index.html" || { echo "Usage: sh publish.sh folder, where the app is already"; exit 1; }
to=$(cd "$1" && pwd)
cd "$(dirname "$0")"
[ "$to" != "$(pwd)" ] || { echo "This is the source of the app."; exit 1; }
version=$(sed -n 's/.*class="qc-version">\(v[0-9.]*\)<.*/\1/p' index.html)
[ -n "$version" ] || { echo "There is no version in index.html."; exit 1; }
[ ! -e "$to/$version" ] || { echo "$version is there already: raise the version in index.html."; exit 1; }

# Its folder, or nothing if its files are next to index.html
before=$(sed -n 's/.*src="\(v[0-9.]*\)\/ui\/app\.js".*/\1/p' "$to/index.html")
if [ -n "$before" ]; then
    find "$to" -mindepth 1 -maxdepth 1 ! -name index.html ! -name "$before" -exec rm -r {} +
fi

mkdir "$to/$version"
git ls-files -z -co --exclude-standard -- . ':!index.html' | xargs -0 tar -cf - | tar -xf - -C "$to/$version"
sed -E "s#(href|src)=\"([A-Za-z][^\":]*)\"#\1=\"$version/\2\"#g" index.html > "$to/index.html"
for file in $(grep -oE "\"$version/[^\"]*" "$to/index.html" | tr -d '"'); do
    [ -f "$to/$file" ] || { echo "The page needs $file, which is missing."; exit 1; }
done
echo "$version is in $to, next to ${before:-the files from before}."
