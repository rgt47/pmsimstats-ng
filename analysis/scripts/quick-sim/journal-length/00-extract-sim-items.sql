.mode tabs
.headers on
SELECT i.key AS key,
  MAX(CASE WHEN f.fieldName = 'title' THEN v.value END) AS title,
  MAX(CASE WHEN f.fieldName = 'date' THEN v.value END) AS date,
  MAX(CASE WHEN f.fieldName = 'pages' THEN v.value END) AS pages,
  MAX(CASE WHEN f.fieldName = 'volume' THEN v.value END) AS vol,
  MAX(CASE WHEN f.fieldName = 'DOI' THEN v.value END) AS doi
FROM items i
JOIN itemData d ON d.itemID = i.itemID
JOIN fields f ON f.fieldID = d.fieldID
JOIN itemDataValues v ON v.valueID = d.valueID
WHERE i.itemID NOT IN (SELECT itemID FROM deletedItems)
  AND i.itemID IN (
    SELECT d2.itemID FROM itemData d2
    JOIN fields f2 ON f2.fieldID = d2.fieldID
    JOIN itemDataValues v2 ON v2.valueID = d2.valueID
    WHERE f2.fieldName = 'publicationTitle'
      AND v2.value LIKE '%Statistics in Medicine%')
GROUP BY i.itemID;
