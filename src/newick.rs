use std::collections::HashMap;
use std::io;

pub struct Tree {
    edges: Vec<Vec<(usize, f64)>>,
    leaves: HashMap<String, usize>,
}

impl Tree {
    pub fn parse(text: &str) -> io::Result<Self> {
        let mut parser = Parser {
            rest: text,
            tree: Self {
                edges: Vec::new(),
                leaves: HashMap::new(),
            },
        };
        parser.subtree(None, 0)?;
        if parser.rest.trim() != ";" {
            return Err(invalid(
                "missing Newick terminator or unexpected trailing tree data",
            ));
        }
        Ok(parser.tree)
    }

    pub fn distances(&self, from: &str) -> io::Result<HashMap<&str, f64>> {
        let start = *self
            .leaves
            .get(from)
            .ok_or_else(|| invalid(format!("tree is missing {from}")))?;
        let mut distances = vec![0.0; self.edges.len()];
        let mut pending = vec![(start, start)];
        while let Some((node, parent)) = pending.pop() {
            for &(next, length) in &self.edges[node] {
                if next != parent {
                    distances[next] = distances[node] + length;
                    pending.push((next, node));
                }
            }
        }
        Ok(self
            .leaves
            .iter()
            .map(|(name, &node)| (name.as_str(), distances[node]))
            .collect())
    }
}

struct Parser<'a> {
    rest: &'a str,
    tree: Tree,
}

impl Parser<'_> {
    fn eat(&mut self, token: char) -> bool {
        self.rest = self.rest.trim_start();
        if let Some(rest) = self.rest.strip_prefix(token) {
            self.rest = rest;
            true
        } else {
            false
        }
    }

    fn token(&mut self) -> &str {
        self.rest = self.rest.trim_start();
        let end = self
            .rest
            .find(|character: char| {
                character.is_whitespace() || matches!(character, '(' | ')' | ':' | ',' | ';')
            })
            .unwrap_or(self.rest.len());
        let (token, rest) = self.rest.split_at(end);
        self.rest = rest;
        token
    }

    fn subtree(&mut self, parent: Option<usize>, depth: usize) -> io::Result<()> {
        if depth > 1024 {
            return Err(invalid("Newick tree nesting exceeds 1024 levels"));
        }
        let node = self.tree.edges.len();
        self.tree.edges.push(Vec::new());
        if self.eat('(') {
            self.subtree(Some(node), depth + 1)?;
            while self.eat(',') {
                self.subtree(Some(node), depth + 1)?;
            }
            if !self.eat(')') {
                return Err(invalid("unclosed Newick clade"));
            }
            self.token(); // FastTree's optional internal support label.
        } else {
            let name = self.token().to_owned();
            if name.is_empty() || self.tree.leaves.insert(name, node).is_some() {
                return Err(invalid("missing or duplicate Newick leaf name"));
            }
        }
        let length = if self.eat(':') {
            self.token()
                .parse::<f64>()
                .ok()
                .filter(|value| value.is_finite())
                .ok_or_else(|| invalid("invalid Newick branch length"))?
        } else {
            0.0
        };
        if let Some(parent) = parent {
            self.tree.edges[parent].push((node, length));
            self.tree.edges[node].push((parent, length));
        }
        Ok(())
    }
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

#[cfg(test)]
mod tests {
    use super::Tree;

    #[test]
    fn measures_paths_across_clades_and_support_labels() {
        let tree =
            Tree::parse("((haplotype1:0.01,A:0.02)0.99:0.3,(haplotype2:0,B:0.02):0.4);").unwrap();
        let from_one = tree.distances("haplotype1").unwrap();
        let from_two = tree.distances("haplotype2").unwrap();
        assert!((from_one["A"] - 0.03).abs() < 1e-10);
        assert!((from_one["B"] - 0.73).abs() < 1e-10);
        assert!((from_two["B"] - 0.02).abs() < 1e-10);
        assert!(Tree::parse("(A:bad,B:0);").is_err());
    }
}
