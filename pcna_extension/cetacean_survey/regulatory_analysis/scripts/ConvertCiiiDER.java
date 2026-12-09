import java.io.*;
import java.util.*;
import analysis.transfacScan.TranscriptionFactor;

public class ConvertCiiiDER {

    public static void main(String[] args) throws Exception {

        Locale.setDefault(Locale.US);

        Map<?, ?> library;

        try (ObjectInputStream in = new ObjectInputStream(
                new FileInputStream(args[0]))) {
            library = (Map<?, ?>) in.readObject();
        }

        TreeMap<String, TranscriptionFactor> motifs = new TreeMap<>();

        for (Map.Entry<?, ?> entry : library.entrySet()) {
            TranscriptionFactor tf = (TranscriptionFactor) entry.getValue();
            motifs.put(entry.getKey().toString(), tf);
        }

        System.out.println("MEME version 4\n");
        System.out.println("ALPHABET= ACGT\n");
        System.out.println("strands: + -\n");
        System.out.println("Background letter frequencies");
        System.out.println("A 0.25 C 0.25 G 0.25 T 0.25\n");

        for (Map.Entry<String, TranscriptionFactor> entry : motifs.entrySet()) {
            TranscriptionFactor tf = entry.getValue();

            String id = entry.getKey();
            String name = tf.getName();
            int width = tf.getRawMatrix().size();

            double nsites = tf.getNumberOfSequencesContributingToMatrix()
                .stream().mapToDouble(Double::doubleValue)
                .average().orElseThrow();

            if (!Double.isFinite(nsites) || nsites <= 0)
                throw new IllegalStateException("Invalid nsites: " + id);

            System.out.printf("MOTIF %s %s%n", id, name);
            System.out.printf(
                "letter-probability matrix: alength= 4 w= %d nsites= %.0f E= 0%n",
                width, Math.max(1, nsites));

            for (int i = 0; i < width; i++) {

                Map<Character, Double> f = tf.getFreqsAtPosition(i);

                double[] row = {
                    f.get('A'), f.get('C'),
                    f.get('G'), f.get('T')
                };

                double sum = Arrays.stream(row).sum();

                if (!Double.isFinite(sum) || sum <= 0 ||
                    Arrays.stream(row).anyMatch(x -> x < 0))
                    throw new IllegalStateException("Invalid row: " + id);

                for (double p : row)
                    System.out.printf(" %.10f", p / sum);

                System.out.println();
            }

            System.out.println();
        }

        System.err.println("Converted motifs: " + motifs.size());
    }
}
