# n = 9: a walk shortcut

**Record:** [W-0205](https://superpermutations.com/w/W-0205) (408,699 letters, 3 below Jay Pantone's W-0202).

The selection behind W-0202 was recovered from the word itself. An exhaustive search for *walk shortcuts* (local
rewrites of a walk of the selection) found one that removes a row by detaching a chain of 4 loops, which lowers the
selection's cost floor by 1. W-0202's word was then moved onto the new selection by word surgery with an exact piece
order. Halfar's polishing passes and our own annealer improved it to 408,699.

## Files

| File | What it does |
|---|---|
| [`recover_sel.py`](recover_sel.py) | Recovers the 7-letter selection of an n = 9 word from the word alone |
| [`shortcut.py`](shortcut.py) | Exhaustive search of local walk rewrites (shortcuts) of a selection |
| [`surgery.py`](surgery.py) | Moves a word onto a selection that differs on a few loops |
| [`jsa.cpp`](jsa.cpp) | Simulated annealing over the cut sets and piece orders of the closed trails |

`shortcut.py` and `surgery.py` import `gcore.py` from
[Jakub Halfar's repository](https://github.com/jhalfar/superpermutations), and his polishing tools were run as
programs. Neither is included here.
