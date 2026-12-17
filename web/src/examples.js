// Examples of each kind of data. "Illustrative" data are made up for the page.

const BENFORD = Array.from({ length: 9 }, (_, i) => Math.log10(1 + 1 / (i + 1)).toFixed(12));

export const EXAMPLES = {
  t22: [
    {
      id: "trial",
      title: "A small clinical trial (illustrative)",
      text: "The χ² test gives p < 0.05, but the exact tests do not.",
      rowNames: ["Treatment", "Placebo"],
      colNames: ["Improved", "Not improved"],
      cells: [
        [9, 3],
        [4, 8],
      ],
    },
    {
      id: "tea",
      title: "The lady tasting tea (Fisher, 1935)",
      text: "8 cups: 4 with the milk first. She found 3 of the 4.",
      rowNames: ["Milk first", "Tea first"],
      colNames: ["Guess: milk first", "Guess: tea first"],
      cells: [
        [3, 1],
        [1, 3],
      ],
    },
  ],
  rxc: [
    {
      id: "job",
      title: "Job satisfaction and income (Agresti, 2002)",
      text: "A 4 × 4 table of 96 workers, from the example of R's fisher.test.",
      rowNames: ["< 15k", "15k–25k", "25k–40k", "> 40k"],
      colNames: ["Very dissatisfied", "A little dissatisfied", "Moderately satisfied", "Very satisfied"],
      cells: [
        [1, 3, 10, 6],
        [2, 3, 10, 7],
        [1, 6, 14, 12],
        [0, 1, 9, 11],
      ],
    },
    {
      id: "dose",
      title: "Side effects at three doses (illustrative)",
      text: "A sparse 2 × 3 table: the χ² approximation is too small.",
      rowNames: ["Side effect", "No side effect"],
      colNames: ["Low dose", "Medium dose", "High dose"],
      cells: [
        [1, 4, 7],
        [6, 3, 2],
      ],
    },
  ],
  mult: [
    {
      id: "mendel",
      title: "Mendel's peas (1866): 9 : 3 : 3 : 1",
      text: "556 seeds of the second generation of a cross.",
      names: ["Round, yellow", "Round, green", "Wrinkled, yellow", "Wrinkled, green"],
      counts: [315, 108, 101, 32],
      probs: ["9/16", "3/16", "3/16", "1/16"],
      equal: false,
    },
    {
      id: "benford",
      title: "Benford's law: first digits of the primes below 10 000",
      text: "1229 primes. Their first digits do not follow Benford's law.",
      names: ["1", "2", "3", "4", "5", "6", "7", "8", "9"],
      counts: [160, 146, 139, 139, 131, 135, 125, 127, 127],
      probs: BENFORD,
      equal: false,
    },
    {
      id: "die",
      title: "Is this die fair? 60 throws (illustrative)",
      text: "Six faces with equal probabilities.",
      names: ["1", "2", "3", "4", "5", "6"],
      counts: [5, 8, 9, 8, 10, 20],
      probs: null,
      equal: true,
    },
  ],
  ord: [
    {
      id: "likert",
      mode: "2k",
      title: "A Likert scale: two groups (illustrative)",
      text: "Answers of two groups on a 5-point scale.",
      rowNames: ["Group A", "Group B"],
      colNames: ["Very poor", "Poor", "Fair", "Good", "Very good"],
      cells: [
        [5, 10, 12, 8, 3],
        [2, 6, 10, 12, 9],
      ],
    },
    {
      id: "scale",
      mode: "p",
      title: "A 5-point scale against equal shares (illustrative)",
      text: "80 answers. Are the 5 levels equally likely?",
      names: ["Very poor", "Poor", "Fair", "Good", "Very good"],
      counts: [12, 20, 25, 18, 5],
      probs: null,
      equal: true,
    },
    {
      id: "week",
      mode: "p",
      title: "Events by day of the week (illustrative)",
      text: "Days of the week are on a circle: see the Watson test.",
      names: ["Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"],
      counts: [4, 3, 2, 3, 6, 4, 3],
      probs: null,
      equal: true,
    },
  ],
};
