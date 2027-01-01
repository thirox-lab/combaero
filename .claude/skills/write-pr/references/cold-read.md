# A cold read

Before a pull request that users will notice is marked ready, let someone read its
text who knows nothing else: Gemini for Claude's texts (`gemini-jobs`, read only, no
cores), Claude for Gemini's. Give the title and body as a file, and these questions:

> You use this software but have never seen its source code. You see the announcement
> of a change below and nothing else. Answer from this text only. If it does not say
> it, answer "not said".
> 1. In one sentence of your own, without the text's technical names: what real-world
>    thing is this about?
> 2. What was wrong or missing before?
> 3. Does a user have to do anything, and whose results change, by how much?
> 4. Quote every word, name or number you could not understand from the text, most
>    disturbing first.
> 5. Which sentence is hardest to read? Quote it.
> 6. Clarity for you, 0 to 10.

Answers 1 to 3 must be right; what 4 and 5 quote is rewritten or goes. Ask for both
halves of the text: in the first trial (combaero, 2027-01-01) five texts had 8 to 8.5
in their first half and 4 in the second. Not a local 7B model: it found nothing.
