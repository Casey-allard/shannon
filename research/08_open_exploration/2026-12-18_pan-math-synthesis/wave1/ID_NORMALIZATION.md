# Wave-1 ID normalization (lead)

The fusion layer reused two local card ids. Raw agent messages are kept unchanged; use
the aliases below when aggregating or citing a card. After aliasing, the 68 red-team
target entries have 68 distinct ids.

| raw file | raw card id | normalized id | pair | note |
| :--- | :--- | :--- | :--- | :--- |
| `fusions/X04.json` | `X05` | `X04b` | F10 ↔ F19 | second card of bundle X04 |
| `fusions/X05.json` | `X05` | `X05` | F01 ↔ F17 | bundle-own id retained |
| `fusions/X08.json` | `X09` | `X08b` | F07 ↔ F03 | second card of bundle X08 |
| `fusions/X09.json` | `X09` | `X09` | F16 ↔ F15 | bundle-own id retained |

Matching red-team aliases: target `X05` in `redteam/X04.json` = **X04b**; target `X09`
in `redteam/X08.json` = **X08b**.  `X05` in `redteam/X05.json` and `X09`/`X09b` in
`redteam/X09.json` keep their names.  `fusions/X09.json` also has card `X09b`
(`F16↔F15`), which is unique.

This is the lead's normalization of the agent outputs; no raw message has been edited.
The integration memo (`integration/SYNTHESIS.md` §7) also asks for this rename.
