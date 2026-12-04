# Brief: end-of-chapter exercises

The author (Sandeep Koranne) was told that the Cell BE edition of this book could not be used
as a textbook, because it had no questions, problems, projects or practice tests. You are
adding that material to some chapters of *Practical Programming on the Blackwell GPU*
(repository `~/GITHUB/ProgrammingTheBlackwellGPU`, LaTeX in `book/`). You own only the chapters
listed in your task.

## Read first
1. `book/review/STYLE_VOICE.md`: the author's voice. The short introduction to each exercise
   set and the explanations in the answers are written in his voice. The items themselves are
   plain, precise imperatives ("Explain why ...", "Write a kernel that ...", "Estimate ...").
2. Each chapter you own, in full: `book/chapters/<stem>.tex`, and every file it `\input`s.
   The Part V wrappers `nd0*` input `book/nesl/s0*.tex`; `ch09b_cudax` inputs
   `book/chapters/cudax/*.tex`. Look at the sources and data the chapter cites (`src/...`,
   `book/data/...`, `book/artifacts/...`) wherever a problem uses them.
3. The macros at the end of `book/preamble.tex` (section "end-of-chapter exercises").

## Files you write (and nothing else)
- `book/chapters/exercises/<stem>.tex`: the exercises. A stub is there now; replace it.
- `book/chapters/exercises/answers/<stem>.tex`: answers to that chapter's practice test.
  It goes into Appendix E (`chapters/appE_answers.tex`, already set up).
- Do not edit chapter files, the preamble, `book.tex` or anything else. Each chapter already
  ends with `\input{chapters/exercises/<stem>}`. If you need a macro that is missing, use
  plain LaTeX instead.

## Structure of `exercises/<stem>.tex`
```latex
\begin{chapterexercises}
<two to four sentences in the author's voice: what the exercises practice, which are
for the reader working alone and which need a GPU or the book's machines>

\exsubsection{Questions}
\begin{exquestions}
\item \exArch{} ... short-answer conceptual question ...
\end{exquestions}

\exsubsection{Problems}
\begin{exproblems}
\item \exAlgo{} \exLevel{2} ... a worked problem: derivation, estimate, small program, analysis
  of a listing or a measured table from the chapter ...
\end{exproblems}

\exsubsection{Projects}
\begin{exprojects}
\item \exProg{} \exLevel{3} ... a multi-day project with a deliverable and a way to validate it ...
\end{exprojects}

\exsubsection{Further Reading}
\begin{exreading}
\item Author(s), \emph{Title}, publisher or venue, year. One sentence on why to read it and
  which section of this chapter it extends.
\end{exreading}

\exsubsection{Practice Test}
<one sentence: time allowed (e.g. 45 minutes), closed or open book; answers in
Appendix~\ref{app:answers}>
\begin{extest}
\item ...
\end{extest}
\end{chapterexercises}
```
Answers file:
```latex
\answersfor{<the chapter's \label, e.g. ch:intro>}
\begin{exanswers}
\item answer to T1 (with one or two lines of reasoning where it matters)
\end{exanswers}
```
Use the chapter's real `\label{...}` (the first `\label` after `\chapter`).

## What goes in
Tag every Question, Problem and Project with one or more axes: `\exArch{}` for computer
architecture (the hardware, its memory hierarchy, ISA, performance models), `\exProg{}` for
programming (CUDA C++, Fortran, Julia, compilers, tools, libraries, debugging), and `\exAlgo{}`
for algorithms (parallel algorithms, complexity, numerics, data structures). The book leans on
these three, so each chapter's set should cover the axes its content supports. Give Problems and
Projects a difficulty `\exLevel{1}`, `\exLevel{2}` or `\exLevel{3}`.

Per ordinary chapter, roughly:
- **Questions:** 8-12 short-answer items testing understanding of the chapter, not trivia.
- **Problems:** 6-10. Use the chapter's own material: its kernels, listings (cite them as
  `Listing~\ref{...}`), tables and figures (`Table~\ref{...}`), and measured numbers. Include
  back-of-envelope performance estimates (roofline, bandwidth, occupancy, Amdahl), reading
  PTX/SASS/IR excerpts, modifying a program from `src/`, proving or analyzing an algorithm.
- **Projects:** 2-4 larger tasks, each with a concrete deliverable and a way to check it,
  e.g. port, extend, measure on a GPU and compare with the chapter's numbers.
- **Further Reading:** 4-8 items. Only works that certainly exist, with correct authors, title,
  venue and year: classic papers and books (Hennessy and Patterson; Kirk, Hwu and El Hajj;
  Blelloch's NESL papers; Harris on reduction; Merrill and Garland on scan and sort; Williams,
  Waterman and Patterson on the roofline; and so on), and NVIDIA's documentation by its exact
  title (e.g. *CUDA C++ Programming Guide*, *Parallel Thread Execution ISA*, *CUDA C++ Best
  Practices Guide*). If you are not certain of a detail, check it with a web search or leave
  the item out. Never invent a reference. Do not use URLs unless they are stable and official.
- **Practice Test:** 6-10 items answerable in 45-60 minutes without a computer: a mix of
  multiple choice (with (a)-(d) options in a nested list), short answer, and one or two short
  problems. Every item has an answer in the answers file. Multiple-choice answers name the
  letter and justify it in one line.

The large chapters (`ch09b_cudax`, `px03_nvcc_pipeline`, `bw07_decode`, the Part V chapters)
may have up to 1.5 times as many items. Chapter 1 and the conclusion (ch24) may have fewer
problems and more discussion questions.

## Rules
- **Correctness first.** Every factual statement, number and answer must agree with the
  chapter. When a problem uses a measured number, quote it as the chapter gives it. Work out
  every numerical answer yourself, and double-check every practice-test answer.
- No item may require the reader to own a GB10. Where a GPU is needed, say "on any recent
  NVIDIA GPU" or "on the book's machines if available", and give a fallback (a CPU or a
  simulation) where reasonable.
- Refer to the book's own material by `\ref` (sections, listings, tables, figures, chapters).
  Every `\ref` must resolve: grep the label first.
- American spelling. No overfull boxes: break long `\code{}` paths with `\allowbreak`.
  Avoid `verbatim` inside list items; use a short `lstlisting` with `style=base` only if
  essential.
- Escape `_`, `%`, `#`, `&` in text.

## Checks before you finish
- `cd book && ./one.sh <stem>` for each of your chapters builds with no errors and no overfull
  boxes from your file. Undefined references to other chapters are fine in a one-chapter
  build, but references inside your own chapter must resolve.
- Make sure the answers file compiles: build a scratch wrapper outside the repo, or check it
  by eye against the macro definitions.
- Do not commit. Do not run git commands that change state.

## Report (under 300 words)
For each chapter: the counts (Q/P/R/reading/test). List any reference you were unsure of and
dropped, and anything in the chapter that looked wrong to you (report it, don't fix it).
