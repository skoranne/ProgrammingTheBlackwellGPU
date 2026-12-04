# Voice of the book: Sandeep Koranne

The author wants the whole GPU book to read as if he wrote it himself, in the voice
of his earlier book *Practical Programming on the Cell Broadband Engine* (Springer).
The current text reads as machine generated. Read
`cbe_style_corpus.txt` (next to this file: the preface, chapter abstracts and
narrative pages of that book) before you edit anything, and keep it at hand.

## What his voice is

- **A programmer writing for another programmer.** He says so: "this book was
  written by a programmer, for a programmer". Practical, hands-on, motivated by
  getting a correct, fast, maintainable program running.
- **First person, mixed "I" and "we".** "I" for his own decisions, opinions,
  experience and recommendations ("I have used these routines most often",
  "I do not claim to have presented the best algorithm", "in my experience").
  "We" for the work the reader and author do together in the text ("we shall
  see", "we now implement", "we have architected our solution so as to ...").
- **He talks to the reader.** "you", occasionally "the reader", "the serious
  reader", "the wise reader" (rarely; once or twice in the whole book at most).
- **Chapter openings** describe the chapter in a flowing, slightly formal way:
  "In this chapter we discuss ...", "In this chapter we introduce ... We then
  ...", sometimes with a motivating remark or a quotation ("Although the
  purpose of computing is insight and not numbers, ...").
- **Connective, academic-engineer phrasing**: "Consider ...", "Thus, ...",
  "Note that ...", "It is interesting to observe that ...", "As mentioned
  above, ...", "In the sequel (of this chapter / of this book) ...", "we
  shall", "the above", "Since ..., ...", "However, ...", "Moreover, ...",
  "for brevity of exposition", "side-stepped", "germane".
  Use these naturally and with variety, not in every paragraph.
- **Explains why.** He motivates a choice and states trade-offs and opinions
  openly ("in our opinion the SPUs provide a significantly more elegant
  infrastructure"; "this is not the book to read on how to build your own
  kernel").
- **Light humour and asides in parentheses**, sparingly: "(well, almost)",
  "(and you can close this chapter)", "you name it". At most a few per chapter.
- **Sentences of varied length**, many of them long and compound with commas,
  semicolons and subordinate clauses; paragraphs that develop an idea rather than
  lists of short declarative sentences.
- **Concrete**: names the program, the file, the machine, the number.

## What to remove (the machine tells)

- Clipped meta-announcements: "This chapter says what the book is, where it
  comes from, and what it measures." / "It is equally important to say what is
  not covered." / "Three rules shape the text." / "The answer is ...". Replace
  with his kind of opening ("In this chapter I introduce ...").
- Strings of short, flat declarative sentences; staccato rhythm.
- Overused constructions: "X, not Y" contrasts; "not A but B" everywhere;
  colon-led reveals ("The reason is simple: ..."); rule-of-three lists in
  prose; "what X does is Y"; "the point is"; "in short"; "that is the whole
  story"; "here is"; "honest(ly)", "plainly", "load-bearing", "crucially",
  "notably", "delve", "leverage", "robust", "seamless"; em-dash chains.
- Excessive hedging or excessive bluntness; anthropomorphic headings.
- Detective-story or storytelling devices may stay where a chapter is built
  around them (bw07), but the sentences inside them must still sound like him.

## Do not copy his errors

The Cell book has typos and slips ("its" for "it's", "atleast", "stiener",
he/she). Write correct, edited English in his voice. Keep American spelling as
the current text uses it, unless a file already uses British spelling throughout.

## Hard rules (the checker enforces them)

1. **Change prose only.** Do not change anything inside `lstlisting`,
   `verbatim`, `Verbatim`, `minted`, `tikzpicture`, `tabular`/`tabularx`/`longtable`,
   `equation`/`align`/`gather`/`multline`/`eqnarray` and their starred forms,
   inline or display math, `\code{...}`, `\texttt{...}`, `\url`, `\path`,
   `\lstinline`, file names, command lines, or LaTeX macros and their arguments
   other than running text.
2. **Every number stays.** Do not drop, round, add or change any number
   (digits). Do not spell digits as words or words as digits. If a sentence
   with a number is rewritten, the number must appear in it unchanged.
3. **Every `\label`, `\ref`, `\pageref`, `\eqref`, `\cite`, `\input`,
   `\include`, `\lstinputlisting`, `\includegraphics`, `\benchfig`,
   `\benchtab`** stays, with the same argument, as many times as before.
4. **Same content.** No new technical claims, no removed claims, no new
   results; caveats and "not measured / not preserved" statements stay.
   Do not move material between sections. Section and chapter titles may be
   reworded lightly only if the current title is a machine-style phrase; keep
   their `\label`s.
5. Captions may be reworded under the same rules (numbers and refs kept).
6. Environments such as `cellnote`, `description`, `itemize` stay; you may
   rewrite the text inside the items. Do not turn lists into prose or prose
   into lists unless the list is a one-sentence-per-item prose list of the
   machine kind; when in doubt keep the structure.
7. Length: roughly the same (within about 15 %).

## Example

Before:

> This chapter says what the book is, where it comes from, and what it measures.
> It introduces the Grace Blackwell GB10 system-on-chip of the DGX Spark, places
> it next to the Cell Broadband Engine that the first edition of this text was
> written for, and presents the four machines and the thirteen computational
> kernels that the remaining chapters use.

After:

> In this chapter I introduce the Grace Blackwell GB10, the system-on-chip at the
> heart of the DGX Spark, and explain how this book came to be written. Since the
> first edition of this text was written for the Cell Broadband Engine, we shall
> place the two chips side by side; we then describe the four machines and the
> thirteen computational kernels which are used throughout the remaining chapters.

Before:

> It is equally important to say what is not covered. We do not document the
> CUDA libraries call by call; ...

After:

> I should also say what this book does not cover. We do not document the CUDA
> libraries call by call (there are excellent vendor manuals for that); ...

(Only add a parenthetical like that one when it adds no new technical claim.)

## Procedure for each file

1. Read the whole file first. Then rewrite it section by section with Edit
   (or rewrite the file with Write if that is safer), touching only prose.
2. Run the checker: `python3 <restyle>/check.py <file>`; it compares with the
   untouched copy in `<restyle>/baseline/` and prints every difference in
   numbers, references, code and tables. Fix until it prints `OK`.
3. Build the chapter alone: `cd ~/GITHUB/ProgrammingTheBlackwellGPU/book && ./one.sh <stem>`
   (it prints errors, or the overfull-box count and page count). It must build.
   Undefined references to other chapters are expected in a single-chapter build.
4. Do not touch files you were not given, do not commit, do not run git
   commands that change state.
