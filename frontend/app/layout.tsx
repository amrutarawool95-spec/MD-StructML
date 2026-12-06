
import type { Metadata } from "next";
import "./globals.css";

export const metadata: Metadata = {
  title: "MD-StructML",
  description:
    "Molecular Dynamics, Structural Biology and Machine Learning Research Workbench"
};

export default function RootLayout({
  children
}: Readonly<{
  children: React.ReactNode;
}>) {
  return (
    <html lang="en">
      <body>{children}</body>
    </html>
  );
}
