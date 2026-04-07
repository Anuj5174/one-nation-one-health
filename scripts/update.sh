if [ ! -d "../database_archive" ]
then
    echo "Archive folder does not exist. Creating folder \"database_archive\""
    mkdir ../database_archive
fi
echo "Moving previous database file to archive"
now="$(date +'%d_%m_%Y')"
mv ../database/main_db.tsv ../database_archive/"$now"_main_db.tsv
echo "File has been archived as "$now"_main_db.tsv"
# Add your custom database source URL here
# curl "YOUR_SOURCE_URL" -o ../database/main_db.tsv