.mode tabs
SELECT p.key, a.key, ia.path
FROM itemAttachments ia
JOIN items a ON a.itemID = ia.itemID
JOIN items p ON p.itemID = ia.parentItemID
WHERE ia.contentType = 'application/pdf' AND a.itemID NOT IN (SELECT itemID FROM deletedItems);
